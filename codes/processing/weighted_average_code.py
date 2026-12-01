import numpy as np
import pandas as pd
idxS = pd.IndexSlice
import os
from time import time
import datetime
from datetime import timedelta


def filter_Vcmax25(df, GPP_opt):
    '''
    create Vcmax25 columns from different epsilons, which is a parameter in the definition on light saturation: Amax - GPP_DT < eps*Amax
    '''
    for eps in [10, 15, 20]:
        V = 'Vcmax25_%s_%s'%(GPP_opt, eps)
        df[V] = df['Vcmax25_leaf_%s'%(GPP_opt)]
        # also filter out for negative Vcmax25 (later remove)
        mask_n = df[V] < 0
        df.loc[mask_n, V] = np.nan
        mask = ~(df['flag_light_sat_%s'% eps] == 1)
        # light-saturation mask
        df.loc[mask, V] = np.nan
    
    return df

# def hard_filter_vcmax(df, GPP_opt, threshold=15, vmax=200.0):
#     """
#     Hard physiological filter for Vcmax25 (μmol m⁻² s⁻¹).
#     Values above vmax are set to NaN.
#     """
#     col = 'Vcmax25_%s_%s'%(GPP_opt, threshold)
#     df.loc[df[df[col] > vmax].index, col] = np.nan
#     #df.loc[df[col] > vmax, col] = np.nan
#     return df


def compute_max_variance_bin(SMbin, days=1):
    '''
    compute maximum difference in bin number within the window 
    '''
    idx = SMbin[days:-days].index
    save = pd.DataFrame(index=SMbin.index, columns=['0'])
    save.loc[idx, '0'] = SMbin
    
    for d in range(1, days+1):
        idx_m = idx - timedelta(days=d)
        idx_p = idx + timedelta(days=d)
        save.loc[idx, '-'+str(d)] = SMbin[idx_m].values
        save.loc[idx, '+'+str(d)] = SMbin[idx_p].values
    
    save['max'] = save.max(axis=1)
    save['min'] = save.min(axis=1)
    
    save['max_diff'] = save['max'] - save['min']
    return save['max_diff']

def determine_window_size(df):
    '''
    determine the window size base on the d(SWC)/d(days). if d(SWC)/d(D)==0, then the window size is D-days.
    save the window size as 'half_window'. 'half_window' ranges from 0-3, corresponding to 1-7 days of window interval.
    mark timestamps (date) with a window as 'flag_window'==1.
    '''
    if 'date' not in df.columns:
        df['date'] = df.index.date

    groupby = df.groupby('date').mean()
    groupby.index = pd.DatetimeIndex(groupby.index)
    SMbin = groupby['SWC_bin']

    # moving window for Vcmax25 is from (day - half_window) to (day + half_window).
    # so the default window size is 1 by setting the half_window to 0.
    # maximum window size is 7 days (=1 week) by setting the half_window to 3.
    # initialize half_window to 0.
    groupby['half_window'] = 0
    groupby['flag_window'] = np.nan
    # find the window size base on SWC bin
    for days in [1, 2, 3]:
        maxdiff = compute_max_variance_bin(SMbin, days=days)
        zero_idx = maxdiff[maxdiff<=1].index
        # determine the half window
        groupby.loc[zero_idx, 'half_window'] = days
    
    s_window = groupby[['half_window']]

    return s_window

def moving_window_averaging(df, window, var):
    # apply smoothing function using the dynamic SWC window
    y = df[var].values
    h = window.values
    n = len(y)

    # first remove outliers
    y_t = np.nanquantile(y, 0.99)
    nanmask = y > y_t
    y[nanmask] = np.nan
    
    y_smooth = np.empty(n)
    y_smooth[:] = np.nan
    
    for i in range(n):
        hi = int(h[i])
        lo = max(0, i - hi)
        up = min(n, i + hi + 1)
        y_smooth[i] = np.nanmean(y[lo:up])

    df[var+'_smooth'] = y_smooth
    
    return df

def apply_windows(df, GPP_opt, window, threshold):
    """
    returns daily Vcmax25 values with different moving windows.
    size of the moving window is given by `window` argument.
    input dataframe or series is expected to have half-hourly resolution DatetimeIndex, while window must have daily DatetimeIndex.
    """

    Vcmax = pd.DataFrame(index=window.index, columns=['mean', 'var', 'count'])
    #print('Vcmax25 points to smooth:',window.index.size)
    
    if 'date' not in df.columns:
        df['date'] = df.index.date
    tar_v = 'Vcmax25_%s_%s'%(GPP_opt, threshold)
    groupby = df[['date', tar_v]].groupby('date') # index is still 'date' instance
    # note that target Vcmax25 is already cleaned up version (rain, GS, Gveg outlier)
    
    # precompute stats components
    count = groupby.count() # sum the daily counts
    sum_1 = groupby.sum()   # mean the daily means
    sum_2 = groupby.apply(lambda x: (x**2).sum())

    # w = half window
    for w in range(0, 4):
        # grouped operation for the pts with same window size
        idx = window[window['half_window']==w].index
        
        tmp_count = count.loc[idx, tar_v].copy(deep=True)
        tmp_sum_1 = sum_1.loc[idx, tar_v].copy(deep=True)
        tmp_sum_2 = sum_2.loc[idx, tar_v].copy(deep=True)
        
        # for half_window larger than 0
        for i in range(1, w+1): 
            # upper-half window
            idx_p = window.index.intersection(idx + timedelta(days=int(i)))
            idx_ = idx_p - timedelta(days=int(i))
            tmp_count.loc[idx_, ] += count.loc[idx_p,tar_v].fillna(0).values  # N pts within upper-half window
            tmp_sum_1.loc[idx_, ] += sum_1.loc[idx_p,tar_v].fillna(0).values  # sum of X within upper-half window
            tmp_sum_2.loc[idx_, ] += sum_2.loc[idx_p,tar_v].fillna(0).values  # sum of X^2 within upper-half window
            
            # lower-half_window
            idx_m = window.index.intersection(idx - timedelta(days=int(i)))
            idx_ = idx_m + timedelta(days=int(i))
            tmp_count.loc[idx_, ] += count.loc[idx_m,tar_v].fillna(0).values  # N pts within lower-half window
            tmp_sum_1.loc[idx_, ] += sum_1.loc[idx_m,tar_v].fillna(0).values  # sum of X within lower-half window
            tmp_sum_2.loc[idx_, ] += sum_2.loc[idx_m,tar_v].fillna(0).values  # sum of X^2 within lower-half window
        
        
        # consider dates w/ zero pts
        Vcmax.loc[idx, 'count'] = tmp_count
        idx_val = tmp_count[tmp_count > 0].index
        Vcmax.loc[idx_val, 'mean'] = tmp_sum_1[idx_val]/tmp_count[idx_val]
        Vcmax.loc[idx_val, 'var'] = (tmp_sum_2[idx_val]/tmp_count[idx_val] - Vcmax.loc[idx_val, 'mean']**2)

    Vcmax['score'] = calculate_daily_score(Vcmax)
    return Vcmax

def calculate_daily_score(s):
    std = s['var']**0.5
    n = s['count']
    score = n**0.5/(std + 1e-3) # to avoid division by zero in case there is only one value, but it is already filtered out.
    
    # drop evaluation if there are less than 3 pts within a window
    score[n < 3] = np.nan 
    
    return score

def smoothing_Vcmax25(df, GPP_opt, threshold='15', half_window=None):
    '''
    wrapper code for smoothing Vcmax25. Input dataframe is raw half-hourly Vcmax25 dataframe.
    '''
    df = filter_Vcmax25(df, GPP_opt)
    if half_window is None:
        half_window = determine_window_size(df) 
    V = apply_windows(df, GPP_opt, half_window, threshold) # V_series is generated based on the index of half_window.
    V = pd.concat([V, half_window], axis=1)

    return V

def calculate_final_weight(V_dict, window, idx):
    '''
    1. aggregate all index
    2. find daily weight for each product
    ADD COUNT AND CI
    '''
    W = pd.DataFrame(index=idx)
    V = pd.DataFrame(index=idx)
    var = pd.DataFrame(index=idx)
    # merge all data from different options
    for col_name, df in V_dict.items():
        df = df.rename(columns={'score':f'{col_name}_score', 'mean':f'{col_name}_val', 'var':f'{col_name}_var'})
        W = pd.merge(left=W, right=df[f'{col_name}_score'], left_index=True, right_index=True, how='left')
        V = pd.merge(left=V, right=df[f'{col_name}_val'], left_index=True, right_index=True, how='left')
        var = pd.merge(left=var, right=df[f'{col_name}_var'], left_index=True, right_index=True, how='left')
    
    # sum weight and define ratio
    W['score_sum'] = W.sum(axis=1)
    # remove pts w/ zero valid values
    idx_save = W[W['score_sum']>0].index
    # initialize container
    weighted_val = pd.Series(0.0, index=W.index)
    weighted_var = pd.Series(0.0, index=var.index)
    for col_name in V_dict.keys():
        weight = W.loc[idx_save, f'{col_name}_score'] / W.loc[idx_save, 'score_sum'] # scaled weight
        value = V.loc[idx_save, f'{col_name}_val'] # mean
        value_2 = var.loc[idx_save, f'{col_name}_var'] + value**2 # averaged sum of X^2, so restore 1/N X^2 from var + mean^2
        
        valid = weight.notna()
        weighted_val[idx_save[valid]] += weight[valid] * value[valid]
        weighted_var[idx_save[valid]] += weight[valid] * value_2[valid]
    weighted_var -= weighted_val**2 
    
    V['Vcmax25_final'] = weighted_val
    V['Vcmax25_final'] = V['Vcmax25_final'].replace(0.0, np.nan)
    V['Vcmax25_final_var'] = weighted_var
    namask = V['Vcmax25_final'].isna()
    V['Vcmax25_final_var'][namask] = np.nan
    V = moving_window_averaging(V, window, 'Vcmax25_final')     # 'Vcmax25_final_smooth'
    V = moving_window_averaging(V, window, 'Vcmax25_final_var') # 'Vcmax25_final_var_smooth'
    
    # replace nan into 0 for cases when at least one option gives effective Vcmax value
    mask = W['score_sum'] != 0
    W.loc[mask] = (W.loc[mask].fillna(0.0))
    return W, V

def calc_time_diff_from_gapfill(w, ffill_mask, bfill_mask, lim=7):
    idx = w.index
    mask = w.notna()
    source_index = pd.Series(idx.where(mask), index=idx)

    # forward fill
    ffill_source = source_index.ffill(limit=lim)
    dt_ffill = ffill_source.index - ffill_source
    dt_ffill_days = (dt_ffill.dt.total_seconds() / (60 * 60 * 24)).apply(lambda x: np.floor(x))
    # backward fill
    bfill_source = source_index.bfill(limit=lim)
    dt_bfill = bfill_source - bfill_source.index
    dt_bfill_days = (dt_bfill.dt.total_seconds() / (60 * 60 * 24)).apply(lambda x: np.floor(x))
    
    return dt_ffill_days[ffill_mask], dt_bfill_days[bfill_mask]
    
def weight_gapfilling_function(df, idx_gap):
    '''
    for Vcmax25 gap filling
    '''
    # initialize the SWC_bin_filled column
    df_save = df.to_frame(name='weight')
    df_save['weight_filled'] = df
    
    # filling gap w/ forward-fill
    ffill = df.ffill(limit=7)  # 336 half-hourly steps = 7 days
    ffill_values = ffill[idx_gap] # values that are forward-gapfilled
    df_save.loc[idx_gap, 'weight_ffill'] = ffill_values   # add to df
    ffill_mask = ~df_save['weight_ffill'].isna()
    
    # filling gap w/ backward-fill
    bfill = df.bfill(limit=7)  
    bfill_values = bfill[idx_gap] # values that are backward-gapfilled
    df_save.loc[idx_gap, 'weight_bfill'] = bfill_values   # add to df
    bfill_mask = ~df_save['weight_bfill'].isna()

    time_diff_ffill_days, time_diff_bfill_days = calc_time_diff_from_gapfill(df, ffill_mask, bfill_mask, lim=7)

    # create a dataframe 'df_fill' that contains ffill and bfill info
    df_ffill = pd.concat([ffill_values, time_diff_ffill_days], axis=1)
    df_ffill.columns = ['f_val', 'f_dt']
    df_bfill = pd.concat([bfill_values, time_diff_bfill_days], axis=1)
    df_bfill.columns = ['b_val', 'b_dt']
    df_fill = pd.merge(left=df_ffill, right=df_bfill, left_index=True, right_index=True, how='outer')

    # Use the closest fill method (ffill or bfill) if within 7 days
    df_save.loc[df_fill.index, 'weight_filled'] = np.where( df_fill['f_dt'].isna(), 
                                                       df_fill['b_val'],   # if f_dt is NaN → use b_val
                                                        np.where(
                                                            df_fill['b_dt'].isna(), df_fill['f_val'],   # else if b_dt is NaN → use f_val
                                                            np.where(df_fill['f_dt'] <= df_fill['b_dt'], df_fill['f_val'], df_fill['b_val'])  # else choose min-dt 
                                                        )
                                                    )

    
    return df_save[['weight', 'weight_filled']]

def score_gapfill_nearest(series, lim=7, idx_forbid_source=None, idx_fill=None):
    """
    Nearest-day gapfilling (ffill/bfill) within ±lim steps (days if daily index).
    especially for ET partitioning: Gveg:Gsoil can be valid even though there are no effective Vcmax25 points.
    series: pd.Series of scores for one ensemble member
    idx_forbid_source: Index of dates that should not be used as source values (optional)
    idx_fill: Index of dates you *intend* to fill (optional). If provided, we fill only these.
    """
    s = series.copy()

    # Optionally forbid some dates from being sources (not fill targets)
    if idx_forbid_source is not None and len(idx_forbid_source) > 0:
        s.loc[idx_forbid_source] = np.nan

    # Candidate fills
    s_ffill = s.ffill(limit=lim)
    s_bfill = s.bfill(limit=lim)

    # Decide where to fill: either all NaNs, or only idx_fill ∩ NaNs
    if idx_fill is None:
        target_mask = s.isna()
    else:
        target_mask = s.isna() & s.index.isin(idx_fill)

    ffill_mask = target_mask & ~s_ffill.isna()
    bfill_mask = target_mask & ~s_bfill.isna()

    ffill_values = s_ffill[ffill_mask]
    bfill_values = s_bfill[bfill_mask]

    dt_ffill, dt_bfill = calc_time_diff_from_gapfill(s, ffill_mask, bfill_mask, lim=lim)

    df_ffill = pd.concat([ffill_values, dt_ffill], axis=1)
    df_ffill.columns = ['f_val', 'f_dt']
    df_bfill = pd.concat([bfill_values, dt_bfill], axis=1)
    df_bfill.columns = ['b_val', 'b_dt']

    df_fill = pd.merge(df_ffill, df_bfill, left_index=True, right_index=True, how='outer')

    s_filled = series.copy()  # keep original series; fill only where allowed

    # Nearest-neighbor selection
    s_filled.loc[df_fill.index] = np.where(
        (df_fill['f_dt'] <= lim),
        df_fill['f_val'],
        np.where(
            (df_fill['b_dt'] <= lim) &
            ((df_fill['f_dt'] > df_fill['b_dt']) | df_fill['f_dt'].isna()),
            df_fill['b_val'],
            np.nan
        )
    )

    return s_filled

def gapfill_ensemble_scores(
    df_score,
    idx_empty,
    idx_forbid_source,
    lim=7
):
    """
    Apply nearest-neighbor gapfilling to all ensemble score columns.
    """

    df_filled = df_score.copy()

    for col in df_score.columns:
        df_filled[col] = score_gapfill_nearest(
            df_score[col],
            lim=lim,
            idx_forbid_source=idx_forbid_source,     # or your non-growing-season index if you have one
            idx_fill=idx_empty          # fill only empty-score days (optional)
        )

    return df_filled

def calculate_group_score(df_w):
    '''
    calculate sum of score by SEB correction x GPP partition group.
    df_w is weight dataframe, cols are 
    '''
    cols = df_w.columns
    group_keys = cols.str.extract(r'^(Bcorr|Hcorr|LEcorr|uncorr)_(DT|NT)')

    df_group_map = pd.DataFrame({
        'column': cols,
        'SEB': group_keys[0],
        'GPP': group_keys[1],
    })
    
    df_group_map['group'] = (
        df_group_map['SEB'] + '_' + df_group_map['GPP']
    )
    
    df_group_score = (
        df_w
        .groupby(df_group_map.set_index('column')['group'], axis=1)
        .sum()
    ).sum(axis=0)
    
    df_weight_fallback = pd.DataFrame(index=df_w.columns, columns=['score'])
    
    for group, members in df_group_map.groupby('group')['column']:
        group_weight = df_group_score[group]
    
        df_weight_fallback.loc[members, 'score'] = (
            group_weight / len(members)
        )
    df_weight_fallback = df_weight_fallback.replace(0, np.nan)

    return df_weight_fallback


def calculate_E_T_ratio_ensemble(df_raw, df_W, window, ET_dict, idx, count_threshold=7):
    '''
    Here df_W is daily resolution weight computed for Vcmax25. 
    Returns weighted ensemble of daily E:T and half-hourly E:T
    Drop the date if number of available points of complete energy flux measurements are less than count_threshold
    '''
    # initialize dataframe for E and T
    df_E = pd.DataFrame(index=idx)
    df_T = pd.DataFrame(index=idx)
    df_ET = pd.DataFrame(index=idx)
    
    df_E['date'] = df_E.index.date
    df_T['date'] = df_T.index.date
    df_ET['date'] = df_ET.index.date
    
    # merge all data from different options
    for col_name, df in ET_dict.items():
        df['T:ET'] = df['T']/(df['E']+df['T'])
        df = df.rename(columns={'E':f'{col_name}_E', 'T':f'{col_name}_T', 'T:ET':f'{col_name}_T:ET'})
        df_E = pd.merge(left=df_E, right=df[f'{col_name}_E'], left_index=True, right_index=True, how='left')
        df_T = pd.merge(left=df_T, right=df[f'{col_name}_T'], left_index=True, right_index=True, how='left')
        df_ET = pd.merge(left=df_ET, right=df[f'{col_name}_T:ET'], left_index=True, right_index=True, how='left')
    
    
    # compute daily T:ET ratio
    # drop the date if number of available points of complete energy flux measurements are less than count_threshold
    daily_count = df_ET.groupby('date').count()  # counting the size = non-nan points
    daily_count.index = pd.to_datetime(daily_count.index)
    
    nan_mask = (df_raw['flag_daytime']!=1) | (df_raw['flag_GS']!=1) | (df_raw['flag_rain']==1)
    nan_index = df_raw[nan_mask].index
    df_raw['flag_daytime_wo_rain'] = df_raw['flag_daytime']
    df_raw.loc[nan_index, 'flag_daytime_wo_rain'] = np.nan
    
    daily_count = df_ET.groupby('date').count()  # counting the size = non-nan points
    daily_count.index = pd.to_datetime(daily_count.index)
    daily_daytime = df_raw[['Date', 'flag_daytime_wo_rain']].groupby('Date').sum()  # flag_daytime is binary so sum = size of subdaily daytime points
    daily_daytime.index = pd.to_datetime(daily_daytime.index)
    #count_mask = daily_count.lt(0.6 * daily_daytime['flag_daytime_wo_rain'], axis=0).fillna(False) # this is too strict
    count_mask = (daily_count < count_threshold).to_numpy()
    
    # From Gs calculation, we already removed points if either E or T is missing
    # so simply doing daily sum should be okay
    daily_sum_E = df_E.groupby('date').sum()
    daily_sum_E.index = pd.to_datetime(daily_sum_E.index)
    daily_sum_E.values[count_mask] = np.nan
    
    daily_sum_T = df_T.groupby('date').sum()
    daily_sum_T.index = pd.to_datetime(daily_sum_T.index)
    daily_sum_T.values[count_mask] = np.nan
    
    # gapfill the daily weight (Vcmax25 estimate may not exist but still T:ET can be valid)
    df_w = df_W.drop(columns=['score_sum']).copy() 
    cols = df_w.columns.str.replace('_score', '', regex=False)
    df_w.columns = cols
    # Tier 1 gapfilling: nearby day (limit 7 days)
    GS = df_raw[['Date', 'flag_GS']].groupby('Date').max()
    GS.index = pd.to_datetime(GS.index)
    idx_nonGS = GS[GS['flag_GS']==0].index
    idx_GS = GS[GS['flag_GS']==1].index
    
    idx_empty = (df_w[df_w.sum(axis=1) == 0].index).intersection(idx_GS) # indices that needs to be filled
    df_w_f = gapfill_ensemble_scores(df_w, idx_empty, idx_nonGS, lim=7)
    
    # Tier 2 gapfilling: using group value (just use SEB and GPP)
    df_weight_fallback = calculate_group_score(df_w)
    long_gap_mask = df_w_f[df_w_f.sum(axis=1) == 0].index.intersection(idx_GS) 
    
    for item in df_w_f.columns:
        df_w_f.loc[long_gap_mask, item] = df_weight_fallback.loc[item, 'score']
    
    # masking: mask the weight for missing ET values
    mat_ET = daily_sum_T.values / (daily_sum_E.values + daily_sum_T.values)
    nanmask = np.isnan(mat_ET)
    
    # also mask the daily weight to update the sum of weights
    df_weight_daily_for_ET = df_w_f.copy()
    df_weight_daily_for_ET[nanmask] = np.nan
    df_weight_daily_for_ET['score_sum'] = df_weight_daily_for_ET.sum(axis=1)
    df_weight_daily_for_ET['score_sum'] = df_weight_daily_for_ET['score_sum'].replace(0.0, np.nan)
    df_weight_daily_for_ET = df_weight_daily_for_ET.div(df_weight_daily_for_ET['score_sum'], axis=0)
    mat_daily_weight = df_weight_daily_for_ET.drop(columns='score_sum').values
    
    df_ET_daily = pd.DataFrame(
        mat_ET,
        index=daily_sum_E.index,
        columns=df_ET.drop(columns='date').columns
    )
    
    df_ET_daily_weighted = pd.DataFrame(
        mat_ET * mat_daily_weight,
        index=daily_sum_E.index,
        columns=df_ET.drop(columns='date').columns
    )
    
    df_ET_daily_var = pd.DataFrame(
        mat_ET*mat_ET * mat_daily_weight,
        index=daily_sum_E.index,
        columns=df_ET.drop(columns='date').columns
    )
    
    df_ET_daily['final T:ET'] = df_ET_daily_weighted.sum(axis=1).astype(float)
    df_ET_daily['final T:ET std'] = np.sqrt(df_ET_daily_var.sum(axis=1).astype(float) - df_ET_daily['final T:ET']**2)
    df_ET_daily['final T:ET'] = df_ET_daily['final T:ET'].replace(0, np.nan)
    
    # apply smoothing function using the dynamic SWC window
    y = df_ET_daily['final T:ET'].values
    h = window.values
    n = len(y)
    
    y_smooth = np.empty(n)
    y_smooth[:] = np.nan
    
    for i in range(n):
        hi = int(h[i])
        lo = max(0, i - hi)
        up = min(n, i + hi + 1)
        y_smooth[i] = np.nanmean(y[lo:up])

    df_ET_daily['final T:ET_smooth'] = y_smooth
    
    # create half-hourly weight dataframe
    # initialize container

    # since we already gapfilled weights for E and T, we can directly use it.
    d_weight = df_weight_daily_for_ET.copy()
    d_weight.columns = [item + '_score' for item in d_weight.columns[:-1]] + ['score_sum']
    hh_weight = pd.DataFrame(index=idx)
    # downscale weight to half-hourly resolution
    d_weight['date'] = d_weight.index.date
    hh_weight['date'] = hh_weight.index.date
    hh_weight = pd.merge(left=hh_weight, right=d_weight, on='date', how='left')
    hh_weight.index = idx
    hh_weight.drop(columns='date', inplace=True)
    
    # old code for half-hourly scaling

    # d_weight = df_weight_daily_for_ET
    # d_weight.columns = [item + '_score' for item in d_weight.columns]
    # hh_weight = pd.DataFrame(index=idx)
    # # create new weight df for subdaily points: will use the same one for G0 and G1
    # weighted_ratio_half_h = pd.Series(0.0, index=idx, name='E_final')
    # hh_weight = pd.DataFrame(index=idx)         # container for gap-filled half-hourly weight
    # d_weight = pd.DataFrame(index=df_W.index, columns=df_W.columns)   # container for gap-filled daily weight. note that
    # dic_idx_gap = dict.fromkeys(ET_dict.keys())  # container to save dates need gapfilling
    # dic_idx_hE = dict.fromkeys(ET_dict.keys())   # container to save half-hourly index w/o E values
    
    # for col_name in ET_dict.keys():
    #     # save idx_hE
    #     dic_idx_hE[col_name] = df_E[df_E[f'{col_name}_E'].isna()].index
    #     # filter the dates that has at least one subdaily E
    #     daily_E = df_E[[f'{col_name}_E', 'date']].groupby('date').count()
    #     daily_E.index = pd.to_datetime(daily_E.index)
    #     daily_E = daily_E.replace(0, np.nan)
    #     # find if E exists but weight does not exist, interpolate
    #     idx_gap = daily_E[(~daily_E[f'{col_name}_E'].isna()) & (df_W[f'{col_name}_score'].isna())].index
    #     dic_idx_gap[col_name] = idx_gap
    
    # # gapfill only if all ensembles are nan.
    # idx_no_w = df_W[df_W.sum(axis=1).replace(0.0, np.nan).isna()].index
    # for col_name in dic_idx_gap.keys():
    #     # find dates where weights are missing for all options while E exists
    #     idx_true_gap = dic_idx_gap[col_name].intersection(idx_no_w)
    #     # replace weight column with gap-filled version
    #     d_weight[f'{col_name}_score'] = weight_gapfilling_function(df_W[f'{col_name}_score'], idx_true_gap)['weight_filled']

    # d_weight['date'] = d_weight.index.date
    # hh_weight['date'] = hh_weight.index.date
    # hh_weight = pd.merge(left=hh_weight, right=d_weight, on='date', how='left')
    # hh_weight.index = idx
    # hh_weight.drop(columns='date', inplace=True)
    # # filter out points where E does not exist
    # for col_name, idx_hE in dic_idx_hE.items():여기확인하세요
    #     hh_weight.loc[idx_hE, f'{col_name}_score'] = np.nan
    # hh_weight['score_sum'] = hh_weight.sum(axis=1).replace(0.0, np.nan)
    
    return df_E, df_T, df_weight_daily_for_ET, hh_weight, df_ET_daily



def calculate_G0_G1_ensemble(df_w, ET_dict, idx):
    '''
    here df_W is gapfilled half-hourly resolution weight computed for E/T.
    normalize G0 and G1 for each option by its 95 quantile value
    '''
    G0 = pd.DataFrame(index=idx)
    G1 = pd.DataFrame(index=idx)
    
    # merge all data from different options after standardized
    for col_name, df in ET_dict.items():
        df = df.rename(columns={'G0':f'{col_name}_G0', 'G1':f'{col_name}_G1'})
        
        G0_95 = df[f'{col_name}_G0'].quantile(0.95)
        G1_95 = df[f'{col_name}_G1'].quantile(0.95)
        G0 = pd.merge(left=G0, right=df[f'{col_name}_G0']/G0_95, left_index=True, right_index=True, how='left')
        G1 = pd.merge(left=G1, right=df[f'{col_name}_G1']/G1_95, left_index=True, right_index=True, how='left')

    # mask weight so that it matches with G0 G1 data availability
    w = df_w.drop(columns=['score_sum']).values
    w[G0.isna().values] = np.nan
    df_W = pd.DataFrame(w, index=df_w.index, columns=df_w.columns[:-1])
    df_W['score_sum'] = df_W.sum(axis=1)
    
    # remove pts w/ zero valid values
    idx_save = df_W[df_W['score_sum']>0].index
    # initialize container
    weighted_G0 = pd.Series(0.0, index=G0.index, name='G0_final')
    weighted_G02 = pd.Series(0.0, index=G0.index, name='G0_final_var')
    weighted_G1 = pd.Series(0.0, index=G1.index, name='G1_final')
    weighted_G12 = pd.Series(0.0, index=G1.index, name='G1_final_var')
    
    for col_name in ET_dict.keys():
        weight = df_W.loc[idx_save, f'{col_name}_score']/df_W.loc[idx_save, 'score_sum']
        G0_value = G0.loc[idx_save, f'{col_name}_G0']
        G1_value = G1.loc[idx_save, f'{col_name}_G1']
        
        valid = weight.notna()
        weighted_G0[idx_save[valid]] += weight[valid] * G0_value[valid]
        weighted_G02[idx_save[valid]] += weight[valid] * G0_value[valid]**2
        weighted_G1[idx_save[valid]] += weight[valid] * G1_value[valid]
        weighted_G12[idx_save[valid]] += weight[valid] * G1_value[valid]**2
    
    weighted_G02 -= weighted_G0**2
    weighted_G02[weighted_G02 < 0] = 0.0
    weighted_G12 -= weighted_G1**2
    weighted_G12[weighted_G12 < 0] = 0.0
    
    G0['G0_final'] = weighted_G0
    G0['G0_final'] = G0['G0_final'].replace(0.0, np.nan)
    G0namask = G0['G0_final'].isna()
    G0['G0_final_var'] = weighted_G02
    G0['G0_final_var'][G0namask] = np.nan
    
    G1['G1_final'] = weighted_G1
    G1['G1_final'] = G1['G1_final'].replace(0.0, np.nan)
    G1namask = G1['G1_final'].isna()
    G1['G1_final_var'] = weighted_G12
    G1['G1_final_var'][G1namask] = np.nan
    return G0, G1



############### from the script #################
############### check if error occurs ###########
# def filter_Vcmax25(df, GPP_opt):
#     '''
#     create Vcmax25 columns from different epsilons, which is a parameter in the definition on light saturation: Amax - GPP_DT < eps*Amax
#     '''
#     for eps in [10, 15, 20]:
#         V = 'Vcmax25_%s_%s'%(GPP_opt, eps)
#         df[V] = df['Vcmax25_%s'%(GPP_opt)]
#         mask = ~(df['flag_light_sat_%s'% eps] == 1)
#         df[V][mask] = np.nan
#     return df

# def compute_time_derivative_bin(df, days=1):
#     '''
#     compute d(SWC)/d(2*days), using given d(days). d(SWC) = SWC_{i+days} - SWC_{i-days}. 
#     '''
#     if type(df) == pd.Series:
#         SMbin = df
#     else:
#         if 'date' not in df.columns:
#             df['date'] = df.index.date
#         SMbin = df.groupby('date').mean()['SWC_bin']

#     # temporal gradient of daily soil moisture (SM/day=day-1), using only the endpoints
#     idx = SMbin[days:-days].index
#     idx_m = idx - timedelta(days=days)
#     idx_p = idx + timedelta(days=days)
#     slope = pd.Series((SMbin[idx_p].values - SMbin[idx_m].values)/(2*days), index=pd.DatetimeIndex(idx))
    
#     return slope

# def compute_max_variance_bin(SMbin, days=1):
#     '''
#     compute maximum difference in bin number within the window 
#     '''
#     idx = SMbin[days:-days].index
#     save = pd.DataFrame(index=SMbin.index, columns=['0'])
#     save.loc[idx, '0'] = SMbin
    
#     for d in range(1, days+1):
#         idx_m = idx - timedelta(days=d)
#         idx_p = idx + timedelta(days=d)
#         save.loc[idx, '-'+str(d)] = SMbin[idx_m].values
#         save.loc[idx, '+'+str(d)] = SMbin[idx_p].values
    
#     save['max'] = save.max(axis=1)
#     save['min'] = save.min(axis=1)
    
#     save['max_diff'] = save['max'] - save['min']
#     return save['max_diff']

# def determine_window_size(df):
#     '''
#     determine the window size base on the d(SWC)/d(days). if d(SWC)/d(D)==0, then the window size is D-days.
#     save the window size as 'half_window'. 'half_window' ranges from 0-3, corresponding to 1-7 days of window interval.
#     mark timestamps (date) with a window as 'flag_window'==1.
#     '''
#     if 'date' not in df.columns:
#         df['date'] = df.index.date

#     groupby = df.groupby('date').mean()
#     groupby.index = pd.DatetimeIndex(groupby.index)
#     SMbin = groupby['SWC_bin']

#     # moving window for Vcmax25 is from (day - half_window) to (day + half_window).
#     # so the default window size is 1 by setting the half_window to 0.
#     # maximum window size is 7 days (=1 week) by setting the half_window to 3.
#     # initialize half_window to 0.
#     groupby['half_window'] = 0
#     groupby['flag_window'] = np.nan
#     # find the window size base on SWC bin
#     for days in [1, 2, 3]:
#         maxdiff = compute_max_variance_bin(SMbin, days=days)
#         zero_idx = maxdiff[maxdiff<=1].index
#         # determine the half window
#         groupby.loc[zero_idx, 'half_window'] = days
    
#     s_window = groupby[['half_window']]

#     return s_window

# def apply_windows(df, GPP_opt, window, threshold):
#     """
#     returns daily Vcmax25 values with different moving windows.
#     size of the moving window is given by `window` argument.
#     input dataframe or series is expected to have half-hourly resolution DatetimeIndex, while window must have daily DatetimeIndex.
#     """

#     Vcmax = pd.DataFrame(index=window.index, columns=['mean', 'var', 'count'])
#     #print('Vcmax25 points to smooth:',window.index.size)
    
#     if 'date' not in df.columns:
#         df['date'] = df.index.date
#     tar_v = 'Vcmax25_%s_%s'%(GPP_opt, threshold)
#     groupby = df[['date', tar_v]].groupby('date') # index is still 'date' instance
#     # note that target Vcmax25 is already cleaned up version (rain, GS, Gveg outlier)
    
#     # precompute stats components
#     count = groupby.count() # sum the daily counts
#     sum_1 = groupby.sum()   # mean the daily means
#     sum_2 = groupby.apply(lambda x: (x**2).sum())

#     # w = half window
#     for w in range(0, 4):
#         # grouped operation for the pts with same window size
#         idx = window[window['half_window']==w].index
        
#         tmp_count = count.loc[idx, tar_v].copy(deep=True)
#         tmp_sum_1 = sum_1.loc[idx, tar_v].copy(deep=True)
#         tmp_sum_2 = sum_2.loc[idx, tar_v].copy(deep=True)
        
#         # for half_window larger than 0
#         for i in range(1, w+1): 
#             # upper-half window
#             idx_p = window.index.intersection(idx + timedelta(days=int(i)))
#             idx_ = idx_p - timedelta(days=int(i))
#             tmp_count.loc[idx_, ] += count.loc[idx_p,tar_v].fillna(0).values  # N pts within upper-half window
#             tmp_sum_1.loc[idx_, ] += sum_1.loc[idx_p,tar_v].fillna(0).values  # sum of X within upper-half window
#             tmp_sum_2.loc[idx_, ] += sum_2.loc[idx_p,tar_v].fillna(0).values  # sum of X^2 within upper-half window
            
#             # lower-half_window
#             idx_m = window.index.intersection(idx - timedelta(days=int(i)))
#             idx_ = idx_m + timedelta(days=int(i))
#             tmp_count.loc[idx_, ] += count.loc[idx_m,tar_v].fillna(0).values  # N pts within lower-half window
#             tmp_sum_1.loc[idx_, ] += sum_1.loc[idx_m,tar_v].fillna(0).values  # sum of X within lower-half window
#             tmp_sum_2.loc[idx_, ] += sum_2.loc[idx_m,tar_v].fillna(0).values  # sum of X^2 within lower-half window
        
        
#         # consider dates w/ zero pts
#         Vcmax.loc[idx, 'count'] = tmp_count
#         idx_val = tmp_count[tmp_count > 0].index
#         Vcmax.loc[idx_val, 'mean'] = tmp_sum_1[idx_val]/tmp_count[idx_val]
#         Vcmax.loc[idx_val, 'var'] = (tmp_sum_2[idx_val]/tmp_count[idx_val] - Vcmax.loc[idx_val, 'mean']**2)

#     Vcmax['score'] = calculate_daily_score(Vcmax)
#     return Vcmax

# def calculate_daily_score(s):
#     std = s['var']**0.5
#     n = s['count']
#     score = n**0.5/(std + 1e-3) # to avoid division by zero in case there is only one value, but it is already filtered out.
    
#     # drop evaluation if there are less than 4 pts within a window
#     score[n < 3] = np.nan 
    
#     return score

# def smoothing_Vcmax25(df, GPP_opt, threshold='15', half_window=None):
#     '''
#     wrapper code for smoothing Vcmax25. Input dataframe is raw half-hourly Vcmax25 dataframe.
#     '''
#     df = filter_Vcmax25(df, GPP_opt)
#     if half_window is None:
#         half_window = determine_window_size(df) 
#     V = apply_windows(df, GPP_opt, half_window, threshold) # V_series is generated based on the index of half_window.
#     V = pd.concat([V, half_window], axis=1)

#     return V

# def calculate_final_weight(V_dict, idx):
#     '''
#     1. aggregate all index
#     2. find daily weight for each product
#     '''
#     W = pd.DataFrame(index=idx)
#     V = pd.DataFrame(index=idx)
#     # merge all data from different options
#     for col_name, df in V_dict.items():
#         df = df.rename(columns={'score':f'{col_name}_score', 'mean':f'{col_name}_val'})
#         W = pd.merge(left=W, right=df[f'{col_name}_score'], left_index=True, right_index=True, how='left')
#         V = pd.merge(left=V, right=df[f'{col_name}_val'], left_index=True, right_index=True, how='left')
    
#     # sum weight and define ratio
#     W['score_sum'] = W.sum(axis=1)
#     # remove pts w/ zero valid values
#     idx_save = W[W['score_sum']>0].index
#     # initialize container
#     weighted_val = pd.Series(0.0, index=W.index)
#     for col_name in V_dict.keys():
#         weight = W.loc[idx_save, f'{col_name}_score'] / W.loc[idx_save, 'score_sum']
#         value = V.loc[idx_save, f'{col_name}_val']
#         valid = weight.notna()
#         weighted_val[idx_save[valid]] += weight[valid] * value[valid]
    
#     V['Vcmax25_final'] = weighted_val
#     V['Vcmax25_final'] = V['Vcmax25_final'].replace(0.0, np.nan)
#     return W, V

# def load_ET(case, G_name_dict):
#     site, network, swc_type, Rveg_name, corr_opt, GPP_opt, T_opt = case
    
#     # load data paths
#     src_dir, EBC_dir, Amax_dir, Ra_dir, Ts_dir, Rveg_dir, Vcmax_dir = data_paths(network, swc_type, Rveg_name)
#     Ra_dict = set_directory_paths(corr_opt, GPP_opt, T_opt, Ra_dir, Ts_dir, Rveg_dir, Vcmax_dir)
    
#     # rawdata for the peak GS flag
#     df_r = pd.read_csv(src_dir+site+'.csv', index_col=0, parse_dates=True)
#     gs = df_r['flag_GS']
#     daytime = df_r['flag_daytime']
    
#     # load LE and H
#     if corr_opt == 'corr':
#         df_LE = pd.read_csv(EBC_dir+site+'.csv', index_col=0, parse_dates=True)['LE_corr']
#     else:
#         df_LE = pd.read_csv(src_dir+site+'.csv', index_col=0, parse_dates=True)['LE']

#     # load Gveg data
#     Gveg_path = Ra_dict['Rveg_path']
#     df_Gveg = pd.read_csv(Gveg_path+site+'.csv', index_col=0, parse_dates=True)
    
#     # save values under new dataframe
#     Lv = 45000. # J/mol
    
#     tmp = pd.DataFrame(index=df_r.index, columns=['Gs [mol/m2s]', 'Gveg [mol/m2s]', 'LE [W/m2]', 'ET [mol/m2s]', 'T [mol/m2s]', 'E [mol/m2s]', 'flag_daytime'])
#     tmp['Gveg [mol/m2s]'] = df_Gveg[G_name_dict['Gveg']] * df_Gveg[G_name_dict['R2_flag']]
#     tmp['Gsoil [mol/m2s]'] = df_Gveg[G_name_dict['G0']] * df_Gveg[G_name_dict['R2_flag']]
#     tmp['Gs [mol/m2s]'] = df_Gveg[G_name_dict['Gs']] * df_Gveg[G_name_dict['R2_flag']]
#     tmp['LE [W/m2]'] = df_LE # J/m2s
#     tmp['ET [mol/m2s]'] = df_LE / Lv

#     tmp['T [mol/m2s]'] = tmp['ET [mol/m2s]']*tmp['Gveg [mol/m2s]']/tmp['Gs [mol/m2s]']
#     tmp['E [mol/m2s]'] = tmp['ET [mol/m2s]']*tmp['Gsoil [mol/m2s]']/tmp['Gs [mol/m2s]']
#     tmp['flag_daytime'] = daytime
    
#     tmp['G0'] = df_Gveg[G_name_dict['G0']] * df_Gveg[G_name_dict['R2_flag']]
#     tmp['G1'] = df_Gveg[G_name_dict['G1']] * df_Gveg[G_name_dict['R2_flag']]
    
#     # extract growing season
#     tmp[~gs] = np.nan
#     result = tmp[['T [mol/m2s]', 'E [mol/m2s]', 'G0', 'G1']]
#     result = result.rename(columns={'T [mol/m2s]':'T', 'E [mol/m2s]':'E'})
#     return result

# def calculate_E_T_ensemble(df_W, ET_dict, idx):
#     # initialize dataframe for E and T
#     E = pd.DataFrame(index=idx)
#     T = pd.DataFrame(index=idx)
    
#     E['date'] = E.index.date
#     T['date'] = T.index.date
    
#     # merge all data from different options
#     for col_name, df in ET_dict.items():
#         df = df.rename(columns={'E':f'{col_name}_E', 'T':f'{col_name}_T'})
#         E = pd.merge(left=E, right=df[f'{col_name}_E'], left_index=True, right_index=True, how='left')
#         T = pd.merge(left=T, right=df[f'{col_name}_T'], left_index=True, right_index=True, how='left')
    
    
#     # remove pts w/ zero valid values
#     idx_save = df_W[df_W['score_sum']>0].index
#     # initialize container
#     weighted_E = pd.Series(0.0, index=E.index, name='E_final')
#     weighted_T = pd.Series(0.0, index=T.index, name='T_final')
    
#     for col_name in ET_dict.keys():
#         # take scaled weight for each case
#         daily_weight = pd.DataFrame(index=df_W.index)
#         daily_weight['date'] = daily_weight.index.date
#         daily_weight.loc[idx_save, 'weight'] = df_W.loc[idx_save, f'{col_name}_score'] / df_W.loc[idx_save, 'score_sum']
        
#         # map daily weight into half_hourly weight
#         E_value = pd.merge(left=E[[f'{col_name}_E', 'date']], right=daily_weight, on='date', how='left')
#         E_value.index = E.index
#         E[f'{col_name}_weight'] = E_value['weight']
#         wE_val = E_value[f'{col_name}_E'] * E_value['weight']
#         valid = wE_val.notna()
#         weighted_E[valid] += wE_val[valid]
        
#         T_value = pd.merge(left=T[[f'{col_name}_T', 'date']], right=daily_weight, on='date', how='left')
#         T_value.index = T.index
#         T[f'{col_name}_weight'] = T_value['weight']
#         wT_val = T_value[f'{col_name}_T'] * T_value['weight']
#         valid = wT_val.notna()
#         weighted_T[valid] += wT_val[valid]
        
#     E = pd.merge(left=E, right=weighted_E, left_index=True, right_index=True, how='left')
#     E['E_final'] = E['E_final'].replace(0.0, np.nan)
#     T = pd.merge(left=T, right=weighted_T, left_index=True, right_index=True, how='left')
#     T['T_final'] = T['T_final'].replace(0.0, np.nan)
    
#     return E, T

# def calculate_G0_G1_ensemble(df_W, ET_dict, idx):
#     '''
#     1. aggregate all index
#     2. find daily weight for each product
#     '''
#     G0 = pd.DataFrame(index=idx)
#     G0['date'] = G0.index.date
#     G1 = pd.DataFrame(index=idx)
#     G1['date'] = G1.index.date
    
#     # merge all data from different options
#     for col_name, df in ET_dict.items():
#         df = df.rename(columns={'G0':f'{col_name}_G0', 'G1':f'{col_name}_G1'})
#         G0 = pd.merge(left=G0, right=df[f'{col_name}_G0'], left_index=True, right_index=True, how='left')
#         G1 = pd.merge(left=G1, right=df[f'{col_name}_G1'], left_index=True, right_index=True, how='left')
    
#     # collapse into daily scale
#     G0 = G0.groupby('date').mean()
#     G0.index = pd.to_datetime(G0.index)
#     G1 = G1.groupby('date').mean()
#     G1.index = pd.to_datetime(G1.index)
    
#     # remove pts w/ zero valid values
#     idx_save = df_W[df_W['score_sum']>0].index
#     # initialize container
#     weighted_G0 = pd.Series(0.0, index=G0.index, name='G0_final')
#     weighted_G1 = pd.Series(0.0, index=G1.index, name='G1_final')
    
#     for col_name in ET_dict.keys():
#         weight = df_W.loc[idx_save, f'{col_name}_score'] / df_W.loc[idx_save, 'score_sum']
#         G0_value = G0.loc[idx_save, f'{col_name}_G0']
#         G1_value = G1.loc[idx_save, f'{col_name}_G1']
        
#         valid = weight.notna()
#         weighted_G0[idx_save[valid]] += weight[valid] * G0_value[valid]
#         weighted_G1[idx_save[valid]] += weight[valid] * G1_value[valid]
    
#     G0['G0_final'] = weighted_G0
#     G0['G0_final'] = G0['G0_final'].replace(0.0, np.nan)
#     G1['G1_final'] = weighted_G1
#     G1['G1_final'] = G1['G1_final'].replace(0.0, np.nan)
#     return G0, G1