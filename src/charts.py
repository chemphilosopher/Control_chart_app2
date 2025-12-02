"""
Control Chart Calculations Module

This module implements statistical control charts for pharmaceutical analytical methods:
- Shewhart I-MR (Individual and Moving Range)
- Shewhart Xbar-R (Average and Range)
- EWMA (Exponentially Weighted Moving Average)
- CUSUM (Cumulative Sum)

All calculations follow standard statistical process control methodology and are
designed for GMP pharmaceutical quality control applications.

References:
- Montgomery, D.C. (2013). Statistical Quality Control, 7th Ed.
- AIAG (2005). Statistical Process Control (SPC) Reference Manual
- Wheeler, D.J. & Chambers, D.S. (1992). Understanding Statistical Process Control
- USP <1032>, <1033>, <1034>

Author: Biostatistics & Data Science
"""

import numpy as np
import pandas as pd
from typing import Dict, Any, Optional, Tuple
from scipy import stats


# Statistical constants for control chart calculations
# These are standard SPC constants for subgroup sizes
D2_CONSTANTS = {
    2: 1.128,
    3: 1.693,
    4: 2.059,
    5: 2.326,
    6: 2.534,
    7: 2.704,
    8: 2.847,
    9: 2.970,
    10: 3.078
}

D3_CONSTANTS = {
    2: 0.0,
    3: 0.0,
    4: 0.0,
    5: 0.0,
    6: 0.0,
    7: 0.076,
    8: 0.136,
    9: 0.184,
    10: 0.223
}

D4_CONSTANTS = {
    2: 3.267,
    3: 2.574,
    4: 2.282,
    5: 2.114,
    6: 2.004,
    7: 1.924,
    8: 1.864,
    9: 1.816,
    10: 1.777
}

A2_CONSTANTS = {
    2: 1.880,
    3: 1.023,
    4: 0.729,
    5: 0.577,
    6: 0.483,
    7: 0.419,
    8: 0.373,
    9: 0.337,
    10: 0.308
}


def select_baseline(
    data: pd.DataFrame,
    value_col: str = 'value',
    start_date: Optional[str] = None,
    end_date: Optional[str] = None,
    min_points: int = 20
) -> pd.DataFrame:
    """
    Select baseline data for establishing control limits.

    The baseline period should represent a time when the process was in
    statistical control. Typically 20-30+ data points are recommended.

    Parameters
    ----------
    data : pd.DataFrame
        Full dataset with 'date' and value columns.
    value_col : str, default 'value'
        Name of the value column.
    start_date : str, optional
        Start date for baseline (YYYY-MM-DD format).
    end_date : str, optional
        End date for baseline (YYYY-MM-DD format).
    min_points : int, default 20
        Minimum number of points required for baseline.

    Returns
    -------
    pd.DataFrame
        Baseline data subset.

    Raises
    ------
    ValueError
        If insufficient data points in baseline period.
    """
    baseline = data.copy()

    if start_date is not None:
        baseline = baseline[baseline['date'] >= pd.to_datetime(start_date)]

    if end_date is not None:
        baseline = baseline[baseline['date'] <= pd.to_datetime(end_date)]

    n_baseline = len(baseline)

    if n_baseline < min_points:
        raise ValueError(
            f"Insufficient baseline data: {n_baseline} points found, "
            f"minimum {min_points} required. Consider adjusting baseline "
            f"date range or reducing min_points requirement."
        )

    return baseline


def compute_imr_limits(
    values: pd.Series,
    mr_multiplier: float = 2.66
) -> Dict[str, Any]:
    """
    Compute control limits for Individual and Moving Range (I-MR) chart.

    The I-MR chart (also called X-mR chart) is used for individual measurements
    where subgrouping is not appropriate. This is the most common chart type
    for analytical laboratory data.

    Parameters
    ----------
    values : pd.Series
        Baseline values for computing control limits.
    mr_multiplier : float, default 2.66
        Multiplier for MR chart UCL calculation.
        Standard value is 2.66 (= D4 for n=2).

    Returns
    -------
    dict
        Dictionary containing:
        - 'I_CL': Center line for I chart (mean)
        - 'I_UCL': Upper control limit for I chart
        - 'I_LCL': Lower control limit for I chart
        - 'I_sigma': Estimated process standard deviation
        - 'MR_CL': Center line for MR chart (mean of moving range)
        - 'MR_UCL': Upper control limit for MR chart
        - 'MR_LCL': Lower control limit for MR chart (typically 0)
        - 'n_baseline': Number of baseline points

    Notes
    -----
    Process variation is estimated from the moving range:
        σ = MR_bar / d2
    where d2 = 1.128 for moving ranges (n=2).

    Control limits for I chart:
        UCL = X_bar + 3σ
        LCL = X_bar - 3σ
    """
    values = values.dropna()
    n = len(values)

    if n < 2:
        raise ValueError("Need at least 2 points to compute I-MR limits.")

    # Calculate I chart statistics
    x_bar = values.mean()

    # Calculate moving range
    mr = np.abs(values.diff()).dropna()
    mr_bar = mr.mean()

    # Estimate process standard deviation using moving range
    # σ = MR_bar / d2, where d2 = 1.128 for n=2
    d2 = D2_CONSTANTS[2]
    sigma_hat = mr_bar / d2

    # I chart control limits
    i_ucl = x_bar + 3 * sigma_hat
    i_lcl = x_bar - 3 * sigma_hat

    # MR chart control limits
    # UCL_MR = D4 * MR_bar, where D4 = 3.267 for n=2
    mr_ucl = mr_multiplier * mr_bar
    mr_lcl = 0.0  # D3 = 0 for n=2

    return {
        'I_CL': x_bar,
        'I_UCL': i_ucl,
        'I_LCL': i_lcl,
        'I_sigma': sigma_hat,
        'MR_CL': mr_bar,
        'MR_UCL': mr_ucl,
        'MR_LCL': mr_lcl,
        'n_baseline': n,
        'd2': d2
    }


def compute_xbar_r_limits(
    data: pd.DataFrame,
    value_col: str = 'value',
    subgroup_col: str = 'subgroup',
    subgroup_size: Optional[int] = None
) -> Dict[str, Any]:
    """
    Compute control limits for Xbar-R (Average and Range) chart.

    The Xbar-R chart is used when measurements are collected in rational
    subgroups (e.g., multiple measurements per batch, per day, etc.).

    Parameters
    ----------
    data : pd.DataFrame
        Baseline data with value and subgroup columns.
    value_col : str, default 'value'
        Name of the value column.
    subgroup_col : str, default 'subgroup'
        Name of the column defining subgroups.
    subgroup_size : int, optional
        Expected subgroup size. If provided, validates all subgroups.

    Returns
    -------
    dict
        Dictionary containing:
        - 'Xbar_CL': Center line for Xbar chart
        - 'Xbar_UCL': Upper control limit for Xbar chart
        - 'Xbar_LCL': Lower control limit for Xbar chart
        - 'R_CL': Center line for R chart
        - 'R_UCL': Upper control limit for R chart
        - 'R_LCL': Lower control limit for R chart
        - 'n': Subgroup size
        - 'n_subgroups': Number of subgroups

    Raises
    ------
    ValueError
        If subgroups have inconsistent sizes or insufficient data.
    """
    # Group by subgroup and compute statistics
    grouped = data.groupby(subgroup_col)[value_col]
    subgroup_means = grouped.mean()
    subgroup_ranges = grouped.apply(lambda x: x.max() - x.min())
    subgroup_sizes = grouped.size()

    # Check for consistent subgroup sizes
    unique_sizes = subgroup_sizes.unique()
    if len(unique_sizes) > 1:
        raise ValueError(
            f"Inconsistent subgroup sizes found: {unique_sizes}. "
            f"Xbar-R chart requires equal subgroup sizes."
        )

    n = int(subgroup_sizes.iloc[0])

    if subgroup_size is not None and n != subgroup_size:
        raise ValueError(
            f"Expected subgroup size {subgroup_size}, found {n}."
        )

    if n < 2 or n > 10:
        raise ValueError(
            f"Subgroup size {n} out of valid range [2, 10]. "
            f"Consider using I-MR chart for n=1 or consult SPC references for n>10."
        )

    # Calculate grand mean and average range
    xbar_bar = subgroup_means.mean()
    r_bar = subgroup_ranges.mean()

    # Get control chart constants for subgroup size n
    A2 = A2_CONSTANTS[n]
    D3 = D3_CONSTANTS[n]
    D4 = D4_CONSTANTS[n]

    # Xbar chart control limits
    xbar_ucl = xbar_bar + A2 * r_bar
    xbar_lcl = xbar_bar - A2 * r_bar

    # R chart control limits
    r_ucl = D4 * r_bar
    r_lcl = D3 * r_bar

    return {
        'Xbar_CL': xbar_bar,
        'Xbar_UCL': xbar_ucl,
        'Xbar_LCL': xbar_lcl,
        'R_CL': r_bar,
        'R_UCL': r_ucl,
        'R_LCL': r_lcl,
        'n': n,
        'n_subgroups': len(subgroup_means),
        'A2': A2,
        'D3': D3,
        'D4': D4
    }


def compute_ewma(
    data: pd.DataFrame,
    value_col: str = 'value',
    lambda_: float = 0.2,
    target: Optional[float] = None,
    sigma: Optional[float] = None,
    L: float = 3.0
) -> pd.DataFrame:
    """
    Compute EWMA (Exponentially Weighted Moving Average) statistics and control limits.

    EWMA charts are sensitive to small process shifts and are particularly useful
    for detecting gradual drift in analytical methods. They weight recent data
    more heavily than older data.

    Parameters
    ----------
    data : pd.DataFrame
        Data with value column.
    value_col : str, default 'value'
        Name of the value column.
    lambda_ : float, default 0.2
        Smoothing parameter (0 < λ ≤ 1).
        Smaller λ gives more weight to historical data.
        Common values: 0.1-0.3 for high sensitivity.
    target : float, optional
        Target value (typically baseline mean). If None, computed from data.
    sigma : float, optional
        Process standard deviation. If None, computed from data.
    L : float, default 3.0
        Width of control limits in units of standard error.
        Common values: 2.7-3.0.

    Returns
    -------
    pd.DataFrame
        DataFrame with columns:
        - All original columns from data
        - 'EWMA': EWMA statistic
        - 'EWMA_UCL': Upper control limit (time-varying)
        - 'EWMA_LCL': Lower control limit (time-varying)
        - 'EWMA_CL': Center line (target)

    Notes
    -----
    EWMA formula:
        Z_t = λ * X_t + (1 - λ) * Z_{t-1}
    where Z_0 = target.

    Control limits:
        UCL_t = target + L * σ * sqrt(λ/(2-λ) * [1 - (1-λ)^{2t}])
        LCL_t = target - L * σ * sqrt(λ/(2-λ) * [1 - (1-λ)^{2t}])

    As t → ∞, limits converge to asymptotic values.
    """
    df = data.copy()
    values = df[value_col].values

    # Compute target and sigma if not provided
    if target is None:
        target = np.mean(values)

    if sigma is None:
        # Estimate sigma from moving range
        mr = np.abs(np.diff(values))
        sigma = np.mean(mr) / D2_CONSTANTS[2]

    # Initialize EWMA
    n = len(values)
    ewma = np.zeros(n)
    ewma[0] = values[0]  # or could use target

    # Compute EWMA recursively
    for t in range(1, n):
        ewma[t] = lambda_ * values[t] + (1 - lambda_) * ewma[t-1]

    # Compute time-varying control limits
    ucl = np.zeros(n)
    lcl = np.zeros(n)

    for t in range(n):
        # Standard error of EWMA at time t
        se_t = sigma * np.sqrt(lambda_ / (2 - lambda_) * (1 - (1 - lambda_)**(2*(t+1))))
        ucl[t] = target + L * se_t
        lcl[t] = target - L * se_t

    # Add to dataframe
    df['EWMA'] = ewma
    df['EWMA_UCL'] = ucl
    df['EWMA_LCL'] = lcl
    df['EWMA_CL'] = target

    # Store parameters as attributes (for reporting)
    df.attrs['lambda'] = lambda_
    df.attrs['L'] = L
    df.attrs['target'] = target
    df.attrs['sigma'] = sigma

    return df


def compute_cusum(
    data: pd.DataFrame,
    value_col: str = 'value',
    target: Optional[float] = None,
    sigma: Optional[float] = None,
    k: float = 0.5,
    h: float = 4.0,
    cusum_type: str = 'two-sided'
) -> pd.DataFrame:
    """
    Compute CUSUM (Cumulative Sum) statistics and decision limits.

    CUSUM charts are very sensitive to small sustained shifts in the process mean.
    They accumulate deviations from target and signal when the cumulative sum
    exceeds a threshold.

    Parameters
    ----------
    data : pd.DataFrame
        Data with value column.
    value_col : str, default 'value'
        Name of the value column.
    target : float, optional
        Target value (typically baseline mean). If None, computed from data.
    sigma : float, optional
        Process standard deviation. If None, computed from data.
    k : float, default 0.5
        Reference value (allowance) in units of σ.
        Common values: 0.5σ or 1.0σ.
        Determines the shift size the chart is designed to detect.
    h : float, default 4.0
        Decision interval in units of σ.
        Common values: 4-5σ.
        Determines when to signal out-of-control.
    cusum_type : str, default 'two-sided'
        Type of CUSUM: 'one-sided' or 'two-sided'.

    Returns
    -------
    pd.DataFrame
        DataFrame with columns:
        - All original columns from data
        - 'C_plus': Upper cumulative sum
        - 'C_minus': Lower cumulative sum (for two-sided)
        - 'CUSUM_UCL': Upper decision limit
        - 'CUSUM_LCL': Lower decision limit
        - 'CUSUM_OOC': Boolean flag for out-of-control

    Notes
    -----
    Tabular CUSUM formulas:
        C_plus[t] = max(0, C_plus[t-1] + X[t] - target - k*σ)
        C_minus[t] = max(0, C_minus[t-1] - X[t] + target - k*σ)

    Signal when C_plus > h*σ or C_minus > h*σ.
    """
    df = data.copy()
    values = df[value_col].values

    # Compute target and sigma if not provided
    if target is None:
        target = np.mean(values)

    if sigma is None:
        # Estimate sigma from moving range
        mr = np.abs(np.diff(values))
        sigma = np.mean(mr) / D2_CONSTANTS[2]

    # Scale k and h by sigma
    K = k * sigma
    H = h * sigma

    # Initialize CUSUM
    n = len(values)
    c_plus = np.zeros(n)
    c_minus = np.zeros(n)

    # Compute CUSUM recursively
    for t in range(1, n):
        c_plus[t] = max(0, c_plus[t-1] + values[t] - target - K)
        c_minus[t] = max(0, c_minus[t-1] - values[t] + target - K)

    # Determine out-of-control points
    ooc = (c_plus > H) | (c_minus > H)

    # Add to dataframe
    df['C_plus'] = c_plus
    df['C_minus'] = c_minus
    df['CUSUM_UCL'] = H
    df['CUSUM_LCL'] = -H  # For visualization
    df['CUSUM_CL'] = 0
    df['CUSUM_OOC'] = ooc

    # Store parameters as attributes
    df.attrs['k'] = k
    df.attrs['h'] = h
    df.attrs['target'] = target
    df.attrs['sigma'] = sigma
    df.attrs['cusum_type'] = cusum_type

    return df


def compute_process_capability(
    values: pd.Series,
    lsl: Optional[float] = None,
    usl: Optional[float] = None,
    sigma: Optional[float] = None
) -> Dict[str, float]:
    """
    Compute process capability indices.

    Capability indices measure how well a process meets specifications.
    They should only be computed when the process is in statistical control.

    Parameters
    ----------
    values : pd.Series
        Process data values.
    lsl : float, optional
        Lower specification limit.
    usl : float, optional
        Upper specification limit.
    sigma : float, optional
        Process standard deviation. If None, estimated from data.

    Returns
    -------
    dict
        Dictionary containing:
        - 'Cp': Process capability (if both LSL and USL provided)
        - 'Cpk': Process capability index
        - 'Cpl': Lower process capability
        - 'Cpu': Upper process capability
        - 'mean': Process mean
        - 'sigma': Process standard deviation

    Notes
    -----
    Formulas:
        Cp = (USL - LSL) / (6σ)
        Cpu = (USL - mean) / (3σ)
        Cpl = (mean - LSL) / (3σ)
        Cpk = min(Cpu, Cpl)

    Interpretation:
        Cpk ≥ 1.33: Process capable
        Cpk < 1.00: Process not capable
    """
    mean = values.mean()

    if sigma is None:
        # Estimate from moving range
        mr = np.abs(values.diff()).dropna()
        sigma = mr.mean() / D2_CONSTANTS[2]

    result = {
        'mean': mean,
        'sigma': sigma
    }

    if lsl is not None and usl is not None:
        cp = (usl - lsl) / (6 * sigma)
        result['Cp'] = cp

    if usl is not None:
        cpu = (usl - mean) / (3 * sigma)
        result['Cpu'] = cpu

    if lsl is not None:
        cpl = (mean - lsl) / (3 * sigma)
        result['Cpl'] = cpl

    if lsl is not None and usl is not None:
        cpk = min(result['Cpu'], result['Cpl'])
        result['Cpk'] = cpk

    return result
