"""
Control Chart Rules Module

This module implements Western Electric and Nelson control chart rules for
detecting out-of-control conditions in pharmaceutical analytical processes.

Western Electric Rules (1956):
- Rule 1: Any point beyond ±3σ from center line
- Rule 2: Two out of three consecutive points beyond ±2σ (Zone A or beyond)
- Rule 3: Four out of five consecutive points beyond ±1σ (Zone B or beyond)
- Rule 4: Nine consecutive points on same side of center line

Nelson Rules (1984) - Extended set:
- Rule 5: Six consecutive points all increasing or decreasing (trend)
- Rule 6: Fifteen consecutive points in Zone C (within ±1σ)
- Rule 7: Fourteen consecutive points alternating up and down
- Rule 8: Eight consecutive points outside Zone C (beyond ±1σ)

References:
- Western Electric (1956). Statistical Quality Control Handbook
- Nelson, L.S. (1984). The Shewhart Control Chart—Tests for Special Causes
  Journal of Quality Technology, 16(4), 237-239

Author: Biostatistics & Data Science
"""

import numpy as np
import pandas as pd
from typing import Dict, List, Optional, Any


def classify_zones(
    values: np.ndarray,
    center_line: float,
    sigma: float
) -> np.ndarray:
    """
    Classify each point into control chart zones.

    Control chart zones (Shewhart convention):
    - Zone C: ±1σ from center line (inner third)
    - Zone B: ±1σ to ±2σ from center line (middle third)
    - Zone A: ±2σ to ±3σ from center line (outer third)
    - Beyond: >±3σ from center line

    Parameters
    ----------
    values : np.ndarray
        Data values.
    center_line : float
        Center line (typically mean).
    sigma : float
        Process standard deviation.

    Returns
    -------
    np.ndarray
        Integer array with zone classifications:
        -4: Below -3σ (beyond LCL)
        -3: Zone A lower (-2σ to -3σ)
        -2: Zone B lower (-1σ to -2σ)
        -1: Zone C lower (CL to -1σ)
         0: On center line
        +1: Zone C upper (CL to +1σ)
        +2: Zone B upper (+1σ to +2σ)
        +3: Zone A upper (+2σ to +3σ)
        +4: Above +3σ (beyond UCL)
    """
    # Calculate standardized values (z-scores)
    z = (values - center_line) / sigma

    # Initialize zone array
    zones = np.zeros(len(values), dtype=int)

    # Classify each point
    for i, z_val in enumerate(z):
        if z_val > 3:
            zones[i] = 4
        elif z_val > 2:
            zones[i] = 3
        elif z_val > 1:
            zones[i] = 2
        elif z_val > 0:
            zones[i] = 1
        elif z_val == 0:
            zones[i] = 0
        elif z_val > -1:
            zones[i] = -1
        elif z_val > -2:
            zones[i] = -2
        elif z_val > -3:
            zones[i] = -3
        else:
            zones[i] = -4

    return zones


def rule1_3sigma(
    values: np.ndarray,
    ucl: float,
    lcl: float
) -> np.ndarray:
    """
    Rule 1: Any point beyond ±3σ control limits.

    This is the classical Shewhart rule indicating a special cause.

    Parameters
    ----------
    values : np.ndarray
        Data values.
    ucl : float
        Upper control limit.
    lcl : float
        Lower control limit.

    Returns
    -------
    np.ndarray
        Boolean array indicating violations.
    """
    return (values > ucl) | (values < lcl)


def rule2_2of3_in_zone_a(
    zones: np.ndarray
) -> np.ndarray:
    """
    Rule 2: Two out of three consecutive points in Zone A or beyond (same side).

    Indicates potential shift in process mean.

    Parameters
    ----------
    zones : np.ndarray
        Zone classifications from classify_zones().

    Returns
    -------
    np.ndarray
        Boolean array indicating violations.
    """
    n = len(zones)
    violations = np.zeros(n, dtype=bool)

    for i in range(2, n):
        # Check last 3 points
        window = zones[i-2:i+1]

        # Check upper side (zones 3 or 4)
        upper_in_a = np.sum(np.abs(window) >= 3) >= 2
        all_upper = np.all(window >= 0)

        # Check lower side (zones -3 or -4)
        lower_in_a = np.sum(np.abs(window) >= 3) >= 2
        all_lower = np.all(window <= 0)

        if (upper_in_a and all_upper) or (lower_in_a and all_lower):
            violations[i] = True

    return violations


def rule3_4of5_in_zone_b(
    zones: np.ndarray
) -> np.ndarray:
    """
    Rule 3: Four out of five consecutive points in Zone B or beyond (same side).

    Indicates potential shift in process mean or increase in variability.

    Parameters
    ----------
    zones : np.ndarray
        Zone classifications from classify_zones().

    Returns
    -------
    np.ndarray
        Boolean array indicating violations.
    """
    n = len(zones)
    violations = np.zeros(n, dtype=bool)

    for i in range(4, n):
        # Check last 5 points
        window = zones[i-4:i+1]

        # Check upper side (zones 2, 3, or 4)
        upper_in_b = np.sum(np.abs(window) >= 2) >= 4
        all_upper = np.all(window >= 0)

        # Check lower side (zones -2, -3, or -4)
        lower_in_b = np.sum(np.abs(window) >= 2) >= 4
        all_lower = np.all(window <= 0)

        if (upper_in_b and all_upper) or (lower_in_b and all_lower):
            violations[i] = True

    return violations


def rule4_9_consecutive_same_side(
    zones: np.ndarray,
    n_points: int = 9
) -> np.ndarray:
    """
    Rule 4: N consecutive points on same side of center line.

    Indicates sustained shift in process mean.

    Parameters
    ----------
    zones : np.ndarray
        Zone classifications from classify_zones().
    n_points : int, default 9
        Number of consecutive points (typically 8 or 9).

    Returns
    -------
    np.ndarray
        Boolean array indicating violations.
    """
    n = len(zones)
    violations = np.zeros(n, dtype=bool)

    for i in range(n_points - 1, n):
        window = zones[i - n_points + 1:i + 1]

        # Check if all points are on same side (all positive or all negative)
        if np.all(window > 0) or np.all(window < 0):
            violations[i] = True

    return violations


def rule5_6_trending(
    values: np.ndarray,
    n_points: int = 6
) -> np.ndarray:
    """
    Rule 5: N consecutive points all increasing or all decreasing (trend).

    Indicates systematic drift in the process.

    Parameters
    ----------
    values : np.ndarray
        Data values.
    n_points : int, default 6
        Number of consecutive points (typically 6 or 7).

    Returns
    -------
    np.ndarray
        Boolean array indicating violations.
    """
    n = len(values)
    violations = np.zeros(n, dtype=bool)

    for i in range(n_points - 1, n):
        window = values[i - n_points + 1:i + 1]

        # Check if strictly increasing
        increasing = np.all(np.diff(window) > 0)

        # Check if strictly decreasing
        decreasing = np.all(np.diff(window) < 0)

        if increasing or decreasing:
            violations[i] = True

    return violations


def rule6_15_in_zone_c(
    zones: np.ndarray,
    n_points: int = 15
) -> np.ndarray:
    """
    Rule 6: N consecutive points in Zone C (within ±1σ).

    Indicates unusually low variability, possibly due to miscalculation
    of control limits or stratified data.

    Parameters
    ----------
    zones : np.ndarray
        Zone classifications from classify_zones().
    n_points : int, default 15
        Number of consecutive points (typically 15).

    Returns
    -------
    np.ndarray
        Boolean array indicating violations.
    """
    n = len(zones)
    violations = np.zeros(n, dtype=bool)

    for i in range(n_points - 1, n):
        window = zones[i - n_points + 1:i + 1]

        # Check if all points are in Zone C (zones -1, 0, or 1)
        if np.all(np.abs(window) <= 1):
            violations[i] = True

    return violations


def rule7_14_alternating(
    values: np.ndarray,
    n_points: int = 14
) -> np.ndarray:
    """
    Rule 7: N consecutive points alternating up and down.

    Indicates systematic oscillation, possibly due to two alternating
    processes or overcontrol.

    Parameters
    ----------
    values : np.ndarray
        Data values.
    n_points : int, default 14
        Number of consecutive points (typically 14).

    Returns
    -------
    np.ndarray
        Boolean array indicating violations.
    """
    n = len(values)
    violations = np.zeros(n, dtype=bool)

    for i in range(n_points - 1, n):
        window = values[i - n_points + 1:i + 1]
        diffs = np.diff(window)

        # Check if signs alternate
        signs = np.sign(diffs)
        alternating = np.all(signs[:-1] * signs[1:] < 0)

        if alternating:
            violations[i] = True

    return violations


def rule8_8_outside_zone_c(
    zones: np.ndarray,
    n_points: int = 8
) -> np.ndarray:
    """
    Rule 8: N consecutive points outside Zone C (beyond ±1σ).

    Indicates increased process variability.

    Parameters
    ----------
    zones : np.ndarray
        Zone classifications from classify_zones().
    n_points : int, default 8
        Number of consecutive points (typically 8).

    Returns
    -------
    np.ndarray
        Boolean array indicating violations.
    """
    n = len(zones)
    violations = np.zeros(n, dtype=bool)

    for i in range(n_points - 1, n):
        window = zones[i - n_points + 1:i + 1]

        # Check if all points are outside Zone C (|zones| >= 2)
        if np.all(np.abs(window) >= 2):
            violations[i] = True

    return violations


def apply_control_rules(
    values: pd.Series,
    center_line: float,
    ucl: float,
    lcl: float,
    sigma: float,
    rules_config: Optional[Dict[str, Any]] = None
) -> pd.DataFrame:
    """
    Apply control chart rules to detect out-of-control conditions.

    Parameters
    ----------
    values : pd.Series
        Data values.
    center_line : float
        Center line (typically mean).
    ucl : float
        Upper control limit.
    lcl : float
        Lower control limit.
    sigma : float
        Process standard deviation.
    rules_config : dict, optional
        Dictionary specifying which rules to apply.
        Keys: 'rule1_3sigma', 'rule2_2of3_in_zone_a', etc.
        Values: Boolean (True to apply rule).
        If None, applies only Rule 1.

    Returns
    -------
    pd.DataFrame
        DataFrame with columns:
        - 'value': Original values
        - 'zone': Zone classification
        - 'rule1', 'rule2', ... : Boolean violations for each rule
        - 'any_violation': Boolean indicating any rule violation
        - 'violated_rules': Comma-separated list of violated rule names

    Examples
    --------
    >>> rules_config = {
    ...     'rule1_3sigma': True,
    ...     'rule2_2of3_in_zone_a': True,
    ...     'rule4_9_consecutive_same_side': True
    ... }
    >>> results = apply_control_rules(data['value'], cl, ucl, lcl, sigma, rules_config)
    """
    # Default: apply only Rule 1 if no config provided
    if rules_config is None:
        rules_config = {'rule1_3sigma': True}

    # Convert to numpy array
    vals = values.values

    # Classify zones
    zones = classify_zones(vals, center_line, sigma)

    # Initialize results dataframe
    results = pd.DataFrame({
        'value': vals,
        'zone': zones
    }, index=values.index)

    # Apply each rule if configured
    rule_functions = {
        'rule1_3sigma': lambda: rule1_3sigma(vals, ucl, lcl),
        'rule2_2of3_in_zone_a': lambda: rule2_2of3_in_zone_a(zones),
        'rule3_4of5_in_zone_b': lambda: rule3_4of5_in_zone_b(zones),
        'rule4_9_consecutive_same_side': lambda: rule4_9_consecutive_same_side(
            zones,
            rules_config.get('rule4_n_points', 9)
        ),
        'rule5_6_trending': lambda: rule5_6_trending(
            vals,
            rules_config.get('rule5_n_points', 6)
        ),
        'rule6_15_in_zone_c': lambda: rule6_15_in_zone_c(
            zones,
            rules_config.get('rule6_n_points', 15)
        ),
        'rule7_14_alternating': lambda: rule7_14_alternating(
            vals,
            rules_config.get('rule7_n_points', 14)
        ),
        'rule8_8_outside_zone_c': lambda: rule8_8_outside_zone_c(
            zones,
            rules_config.get('rule8_n_points', 8)
        )
    }

    # Track which rules were violated
    violated_columns = []

    for rule_name, rule_func in rule_functions.items():
        if rules_config.get(rule_name, False):
            violations = rule_func()
            results[rule_name] = violations
            violated_columns.append(rule_name)

    # Compute combined violation flag
    if violated_columns:
        results['any_violation'] = results[violated_columns].any(axis=1)

        # Create list of violated rule names for each point
        def get_violated_rules(row):
            rules = [col for col in violated_columns if row[col]]
            return ', '.join(rules) if rules else ''

        results['violated_rules'] = results.apply(get_violated_rules, axis=1)
    else:
        results['any_violation'] = False
        results['violated_rules'] = ''

    return results


def summarize_violations(rules_df: pd.DataFrame) -> Dict[str, Any]:
    """
    Summarize rule violations for reporting.

    Parameters
    ----------
    rules_df : pd.DataFrame
        Results from apply_control_rules().

    Returns
    -------
    dict
        Summary statistics including:
        - 'n_total': Total number of points
        - 'n_violations': Number of points with violations
        - 'pct_violations': Percentage of points with violations
        - 'violations_by_rule': Count of violations for each rule
        - 'first_violation_index': Index of first violation (if any)
    """
    n_total = len(rules_df)
    n_violations = rules_df['any_violation'].sum()
    pct_violations = 100 * n_violations / n_total if n_total > 0 else 0

    # Count violations by rule
    violations_by_rule = {}
    for col in rules_df.columns:
        if col.startswith('rule'):
            violations_by_rule[col] = int(rules_df[col].sum())

    # Find first violation
    first_violation_idx = None
    if n_violations > 0:
        first_violation_idx = rules_df[rules_df['any_violation']].index[0]

    summary = {
        'n_total': n_total,
        'n_violations': int(n_violations),
        'pct_violations': round(pct_violations, 2),
        'violations_by_rule': violations_by_rule,
        'first_violation_index': first_violation_idx
    }

    return summary


def format_violation_report(summary: Dict[str, Any]) -> str:
    """
    Format violation summary as human-readable text.

    Parameters
    ----------
    summary : dict
        Summary from summarize_violations().

    Returns
    -------
    str
        Formatted report text.
    """
    lines = []
    lines.append("=" * 60)
    lines.append("CONTROL RULE VIOLATION SUMMARY")
    lines.append("=" * 60)
    lines.append(f"Total data points: {summary['n_total']}")
    lines.append(f"Points with violations: {summary['n_violations']} "
                 f"({summary['pct_violations']:.1f}%)")
    lines.append("")

    if summary['n_violations'] > 0:
        lines.append("Violations by rule:")
        for rule, count in summary['violations_by_rule'].items():
            if count > 0:
                rule_name = _get_rule_description(rule)
                lines.append(f"  {rule_name}: {count} violation(s)")

        if summary['first_violation_index'] is not None:
            lines.append("")
            lines.append(f"First violation at index: {summary['first_violation_index']}")
    else:
        lines.append("No control rule violations detected.")
        lines.append("Process appears to be in statistical control.")

    lines.append("=" * 60)

    return '\n'.join(lines)


def _get_rule_description(rule_name: str) -> str:
    """
    Get human-readable description of a rule.

    Parameters
    ----------
    rule_name : str
        Internal rule name (e.g., 'rule1_3sigma').

    Returns
    -------
    str
        Human-readable description.
    """
    descriptions = {
        'rule1_3sigma': 'Rule 1: Point beyond ±3σ',
        'rule2_2of3_in_zone_a': 'Rule 2: 2 of 3 in Zone A',
        'rule3_4of5_in_zone_b': 'Rule 3: 4 of 5 in Zone B',
        'rule4_9_consecutive_same_side': 'Rule 4: 9 consecutive same side',
        'rule5_6_trending': 'Rule 5: 6 points trending',
        'rule6_15_in_zone_c': 'Rule 6: 15 in Zone C',
        'rule7_14_alternating': 'Rule 7: 14 alternating',
        'rule8_8_outside_zone_c': 'Rule 8: 8 outside Zone C'
    }
    return descriptions.get(rule_name, rule_name)
