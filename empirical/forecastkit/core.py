from __future__ import annotations
from dataclasses import dataclass, asdict, replace
from pathlib import Path
import hashlib, json, warnings
import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.linear_model import Ridge, ElasticNet
from sklearn.exceptions import ConvergenceWarning


class ForecastError(ValueError):
    def __init__(self, message, details=None):
        super().__init__(message)
        self.details = details


def month_id(date):
    d = pd.Period(date, freq='M')
    return int(d.year * 12 + d.month - 1)


def date_label(month):
    return f'{month // 12:04d}-{month % 12 + 1:02d}-01'


@dataclass(frozen=True)
class ModelSpec:
    name: str
    kind: str                     # ar, ols, pca, ridge, lasso, elasticnet
    features: tuple[str, ...] | None = None
    ar_lags: tuple[int, ...] = ()  # lag 0 means y(s), predicting y(s+h)
    window_months: int | None = None  # calendar RESPONSE months, not row count
    min_train: int = 40
    components: int = 3
    alpha: float = 1.0
    l1_ratio: float = 0.5
    max_iter: int = 20000
    tol: float = 1e-7
    information_mode: str = 'user_target_minus_one'
    candidates: tuple[dict, ...] = ()
    cv_months: int = 12
    min_cv: int = 6

    def validate(self):
        if self.kind not in {'ar', 'ols', 'pca', 'ridge', 'lasso', 'elasticnet'}:
            raise ForecastError('unknown_model_kind')
        if self.information_mode not in {'user_target_minus_one', 'strict_h_step'}:
            raise ForecastError('unknown_information_mode')
        def integer(v):
            return isinstance(v, (int, np.integer)) and not isinstance(v, (bool, np.bool_))
        for label in ['min_train', 'cv_months', 'min_cv', 'components', 'max_iter']:
            if not integer(getattr(self, label)):
                raise ForecastError('integer_required_' + label)
        if self.window_months is not None and not integer(self.window_months):
            raise ForecastError('integer_required_window_months')
        for label in ['alpha', 'tol', 'l1_ratio']:
            value = getattr(self, label)
            if not isinstance(value, (int, float, np.number)) or not np.isfinite(value):
                raise ForecastError('finite_numeric_required_' + label)
        if self.min_train < 3 or self.cv_months < 1 or self.min_cv < 1:
            raise ForecastError('invalid_minimum_sample')
        if self.window_months is not None and self.window_months < self.min_train:
            raise ForecastError('window_smaller_than_min_train')
        if any(not isinstance(v, (int, np.integer)) or v < 0 for v in self.ar_lags):
            raise ForecastError('ar_lags_must_be_nonnegative_integers')
        if len(set(self.ar_lags)) != len(self.ar_lags):
            raise ForecastError('duplicate_ar_lags')
        if self.kind == 'ar' and not self.ar_lags:
            raise ForecastError('ar_requires_lags')
        if self.kind == 'pca' and self.components < 1:
            raise ForecastError('invalid_components')
        if self.alpha <= 0 or not 0 <= self.l1_ratio <= 1 or self.max_iter < 1 or self.tol <= 0:
            raise ForecastError('invalid_penalty_settings')
        return self


@dataclass
class CalendarData:
    frame: pd.DataFrame
    features: tuple[str, ...]
    source_sha256: str
    information_note: str
    predictor_release_lags: dict[str, int]
    target_release_lag: int = 0

    @classmethod
    def from_frame(cls, frame, *, information_note, features=None,
                   predictor_release_lags=None, target_release_lag=0):
        d = frame.copy()
        if not {'raw_month', 'TARGET_Y'} <= set(d):
            raise ForecastError('input_requires_raw_month_and_TARGET_Y')
        ix = np.array([month_id(x) for x in d.raw_month], dtype=int)
        if len(set(ix)) != len(ix):
            raise ForecastError('duplicate_calendar_month')
        if 'month_id' in d and not np.array_equal(ix, d.month_id.to_numpy()):
            raise ForecastError('month_id_mismatch')
        names = tuple(features if features is not None else [x for x in d if x not in {'raw_month','month_id','TARGET_Y'}])
        if not names or len(set(names)) != len(names):
            raise ForecastError('empty_or_duplicate_feature_dictionary')
        if not set(names) <= set(d):
            raise ForecastError('unknown_features')
        d = d.set_axis(ix).sort_index().loc[:, ['TARGET_Y', *names]]
        d = d.apply(pd.to_numeric, errors='raise').astype(float)
        if np.isinf(d.to_numpy()).any():
            raise ForecastError('infinite_input')
        # Missing months remain missing. No compressed-row shifts or imputation.
        d = d.reindex(np.arange(d.index.min(), d.index.max() + 1))
        lags = dict(predictor_release_lags or {})
        if not set(lags) <= set(names) or any(not isinstance(v, int) or v < 0 for v in lags.values()):
            raise ForecastError('invalid_predictor_release_lags')
        if not isinstance(target_release_lag, int) or target_release_lag < 0:
            raise ForecastError('invalid_target_release_lag')
        if not information_note.strip():
            raise ForecastError('information_note_required')
        sha = hashlib.sha256(d.to_csv().encode('utf8')).hexdigest()
        return cls(d, names, sha, information_note, lags, target_release_lag)

    @classmethod
    def from_csv(cls, path, **kwargs):
        data = cls.from_frame(pd.read_csv(path), **kwargs)
        data.source_sha256 = hashlib.sha256(Path(path).read_bytes()).hexdigest()
        return data


def design(data, spec):
    features = tuple(spec.features if spec.features is not None else data.features)
    if len(set(features)) != len(features) or not set(features) <= set(data.features):
        raise ForecastError('invalid_model_feature_dictionary')
    names, values, availability = [], [], []
    ix = data.frame.index.to_numpy()
    if spec.kind != 'ar':
        for f in features:
            names.append(f); values.append(data.frame[f].to_numpy())
            availability.append(ix + data.predictor_release_lags.get(f, 0))
    for lag in spec.ar_lags:
        names.append(f'AR_y_lag{lag}')
        values.append(data.frame.TARGET_Y.reindex(ix-lag).to_numpy())
        availability.append(ix-lag+data.target_release_lag)
    if not names or len(set(names)) != len(names):
        raise ForecastError('empty_or_duplicate_design')
    return np.column_stack(values), np.column_stack(availability), names


def make_case(data, target, h, spec):
    spec.validate()
    if not isinstance(h, (int, np.integer)) or isinstance(h, (bool, np.bool_)) or h < 1:
        raise ForecastError('h_must_be_positive_integer')
    t = month_id(target); cutoff = t - (1 if spec.information_mode == 'user_target_minus_one' else h)
    test = t-h
    xx, available, names = design(data, spec)
    ix = data.frame.index.to_numpy(); yy_month = ix+h
    yy = data.frame.TARGET_Y.reindex(yy_month).to_numpy()
    eligible = (ix < test) & (yy_month + data.target_release_lag <= cutoff)
    if spec.window_months is not None:
        eligible &= yy_month >= cutoff - spec.window_months + 1
    keep = eligible & np.isfinite(xx).all(axis=1) & np.isfinite(yy) & (available <= cutoff).all(axis=1)
    failure_info = dict(training_pairs=int(keep.sum()),eligible_calendar_pairs=int(eligible.sum()),
                        excluded_training_pairs=int((eligible & ~keep).sum()),predictor_count=len(names),dictionary=names)
    test_ix = np.flatnonzero(ix == test)
    if not len(test_ix):
        raise ForecastError('unavailable_test_month', failure_info)
    j = test_ix[0]
    if not np.isfinite(xx[j]).all():
        raise ForecastError('unavailable_test_feature', failure_info)
    if (available[j] > cutoff).any():
        raise ForecastError('unavailable_by_release_lag', failure_info)
    if keep.sum() < spec.min_train:
        raise ForecastError('insufficient_training_pairs', failure_info)
    x, y, xp = xx[keep], yy[keep], xx[j]
    xdates, ydates = ix[keep], yy_month[keep]
    # Input hash intentionally excludes actual y(t) and all future values.
    digest = hashlib.sha256()
    for a in [x.astype('<f8'), y.astype('<f8'), xp.astype('<f8'), xdates.astype('<i8'), ydates.astype('<i8')]:
        digest.update(a.tobytes())
    digest.update(json.dumps(names).encode())
    meta = dict(target=date_label(t), h=h, test_feature=date_label(test),
                estimation_cutoff=date_label(cutoff), information_mode=spec.information_mode,
                train_first_feature=date_label(xdates[0]), train_last_feature=date_label(xdates[-1]),
                train_first_response=date_label(ydates[0]), train_last_response=date_label(ydates[-1]),
                training_pairs=int(keep.sum()), eligible_calendar_pairs=int(eligible.sum()),
                excluded_training_pairs=int((eligible & ~keep).sum()),
                window_months=spec.window_months, pair_sha256=digest.hexdigest(), dictionary=names,
                predictor_count=len(names), train_feature_dates=[date_label(v) for v in xdates],
                train_response_dates=[date_label(v) for v in ydates])
    return x, y, xp, meta


def fit_predict(x, y, xp, spec):
    xm=x.mean(axis=0); xs=x.std(axis=0); ym=float(y.mean())
    active=xs > np.finfo(float).eps * np.maximum(1, np.abs(xm))
    if spec.kind in {'ols','ar'}:
        z = np.column_stack([np.ones(len(y)), x])
        beta, _, rank, singular = np.linalg.lstsq(z,y,rcond=None)
        if rank != z.shape[1] or len(y) <= z.shape[1]:
            raise ForecastError('rank_deficient_or_saturated_ols')
        prediction=float(np.r_[1,xp] @ beta)
        info=dict(coef=beta[1:].tolist(),intercept=float(beta[0]),rank=int(rank),
                  condition=float(singular.max()/singular.min()),preprocessing='none')
    else:
        if not active.any():
            raise ForecastError('no_varying_predictors')
        a=(x[:,active]-xm[active])/xs[active]; ap=(xp[active]-xm[active])/xs[active]
        info=dict(train_mean=xm.tolist(),train_scale=xs.tolist(),active_columns=np.flatnonzero(active).tolist())
        if spec.kind == 'pca':
            if spec.components > min(a.shape[1], len(y)-2):
                raise ForecastError('too_many_components')
            pc=PCA(n_components=spec.components,svd_solver='full')
            z=pc.fit_transform(a); zp=pc.transform(ap.reshape(1,-1))[0]
            if np.linalg.matrix_rank(z) < spec.components:
                raise ForecastError('rank_deficient_factors')
            beta,_,rank,_=np.linalg.lstsq(np.column_stack([np.ones(len(y)),z]),y,rcond=None)
            prediction=float(np.r_[1,zp]@beta)
            info.update(components=spec.components,loadings=pc.components_.tolist(),
                        explained_variance=pc.explained_variance_ratio_.tolist(),
                        factor_coef=beta[1:].tolist(),intercept=float(beta[0]))
        else:
            if spec.kind == 'ridge':
                model=Ridge(alpha=spec.alpha,fit_intercept=True,solver='svd')
            else:
                ratio=1.0 if spec.kind == 'lasso' else spec.l1_ratio
                if ratio <= 0:
                    raise ForecastError('use_ridge_for_zero_l1_ratio')
                model=ElasticNet(alpha=spec.alpha,l1_ratio=ratio,fit_intercept=True,
                                 max_iter=spec.max_iter,tol=spec.tol,selection='cyclic')
            with warnings.catch_warnings(record=True) as ws:
                warnings.simplefilter('always',ConvergenceWarning)
                model.fit(a,y)
            if any(issubclass(w.category,ConvergenceWarning) for w in ws):
                raise ForecastError('penalized_fit_not_converged')
            prediction=float(model.predict(ap.reshape(1,-1))[0])
            info.update(coef_standardized=model.coef_.tolist(),intercept=float(model.intercept_),
                        alpha=spec.alpha,l1_ratio=1.0 if spec.kind=='lasso' else (spec.l1_ratio if spec.kind=='elasticnet' else None))
    if not np.isfinite(prediction):
        raise ForecastError('nonfinite_prediction')
    return prediction,info


def tune(data,target,h,spec):
    t=month_id(target); cutoff=t-(1 if spec.information_mode=='user_target_minus_one' else h)
    # Every validation outcome is already released at the OUTER estimation cutoff.
    end=cutoff-data.target_release_lag
    valmonths=range(end-spec.cv_months+1,end+1)
    valmonths=[v for v in valmonths if v in data.frame.index and np.isfinite(data.frame.at[v,'TARGET_Y'])]
    if len(valmonths)<spec.min_cv:
        raise ForecastError('insufficient_inner_validation_outcomes')
    records=[]; valid=[]
    allowed={'alpha','l1_ratio','components','ar_lags'}
    for candidate in spec.candidates:
        errors=[];folds=[];failure=None;settings=dict(candidate)
        try:
            if not set(settings)<=allowed:
                raise ForecastError('unsupported_tuning_parameter')
            if 'ar_lags' in settings: settings['ar_lags']=tuple(settings['ar_lags'])
            trial=replace(spec,candidates=(),**settings).validate()
            for v in valmonths:
                x,y,xp,meta=make_case(data,date_label(v),h,trial)
                pred,_=fit_predict(x,y,xp,trial)
                errors.append((data.frame.at[v,'TARGET_Y']-pred)**2)
                folds.append({k:meta[k] for k in ['target','estimation_cutoff','train_last_response','training_pairs','pair_sha256']})
        except (ValueError,np.linalg.LinAlgError) as exc:
            failure=str(exc)
        score=float(np.mean(errors)) if failure is None else None
        records.append(dict(parameters=settings,mse=score,failed=failure,folds=folds))
        if score is not None: valid.append((score,len(records)-1,trial))
    if not valid:
        raise ForecastError('all_inner_candidates_failed',dict(candidates=records,validation_targets=[date_label(v) for v in valmonths]))
    _,winner,best=min(valid,key=lambda v:(v[0],v[1]))
    return best,dict(validation_targets=[date_label(v) for v in valmonths],candidates=records,winner_index=winner,
                     tie_break='first_candidate',validation_missing='omit_unobserved_targets_for_all_candidates')


def forecast_one(data,target,h,spec,arm='unspecified'):
    base=dict(method=spec.name,kind=spec.kind,arm=arm,target=date_label(month_id(target)),h=h,
              source_sha256=data.source_sha256,information_note=data.information_note,
              predictor_release_lags=data.predictor_release_lags,target_release_lag=data.target_release_lag,
              requested_config=asdict(spec),prediction=None,actual=None)
    try:
        spec.validate()
        if not isinstance(h, (int, np.integer)) or isinstance(h, (bool, np.bool_)) or h < 1:
            raise ForecastError('h_must_be_positive_integer')
        t=month_id(target)
        base.update(information_mode=spec.information_mode,window_months=spec.window_months,
                    test_feature=date_label(t-h),
                    estimation_cutoff=date_label(t-(1 if spec.information_mode=='user_target_minus_one' else h)))
        chosen,cv=tune(data,target,h,spec) if spec.candidates else (spec,{})
        x,y,xp,meta=make_case(data,target,h,chosen)
        base.update(meta,tuning=cv,selected_config=asdict(chosen))
        pred,fit=fit_predict(x,y,xp,chosen)
        base.update(status='computed',prediction=pred,fit=fit)
    except (ValueError,np.linalg.LinAlgError) as exc:
        base.update(status='failed',reason=str(exc))
        if getattr(exc, 'details', None) is not None: base['failure_details']=exc.details
    t=month_id(target)
    actual=data.frame.at[t,'TARGET_Y'] if t in data.frame.index else np.nan
    base['actual']=float(actual) if np.isfinite(actual) else None
    if base['status']=='computed':
        base['squared_error']=(base['actual']-base['prediction'])**2 if base['actual'] is not None else None
    return base


def run_forecasts(data,targets,horizons,specs,arm='unspecified'):
    targets, horizons, specs = tuple(targets), tuple(horizons), tuple(specs)
    if len({month_id(str(t)) for t in targets}) != len(targets):
        raise ForecastError('duplicate_target_months')
    if len(set(horizons)) != len(horizons) or len({s.name for s in specs}) != len(specs):
        raise ForecastError('duplicate_horizons_or_model_names')
    for h in horizons:
        if not isinstance(h, (int, np.integer)) or isinstance(h, (bool, np.bool_)) or h < 1:
            raise ForecastError('h_must_be_positive_integer')
        for target in targets:
            for spec in specs:
                yield forecast_one(data,str(target),int(h),spec,arm)
