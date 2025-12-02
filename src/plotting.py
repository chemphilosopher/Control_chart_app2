"""
Plotting Module for Control Charts

This module creates publication-quality control charts for pharmaceutical
analytical methods using matplotlib.

Chart types supported:
- I-MR (Individual and Moving Range)
- Xbar-R (Average and Range)
- EWMA (Exponentially Weighted Moving Average)
- CUSUM (Cumulative Sum)

All plots follow GMP documentation standards with clear labeling,
legends, and annotations for out-of-control conditions.

Author: Biostatistics & Data Science
"""

import matplotlib.pyplot as plt
import matplotlib.dates as mdates
import numpy as np
import pandas as pd
from pathlib import Path
from typing import Dict, Any, Optional, List
from datetime import datetime


# Publication-quality plotting settings
plt.style.use('seaborn-v0_8-darkgrid')
COLORS = {
    'in_control': '#2E86AB',      # Blue for normal points
    'out_of_control': '#E63946',  # Red for violations
    'center_line': '#1D3557',     # Dark blue for CL
    'control_limits': '#F77F00',  # Orange for UCL/LCL
    'spec_limits': '#9D4EDD',     # Purple for specification limits
    'zone_lines': '#CCCCCC'       # Gray for zone boundaries
}


def setup_plot_style():
    """Configure matplotlib for professional pharmaceutical reports."""
    plt.rcParams['figure.dpi'] = 100
    plt.rcParams['savefig.dpi'] = 300
    plt.rcParams['font.family'] = 'sans-serif'
    plt.rcParams['font.sans-serif'] = ['Arial', 'DejaVu Sans']
    plt.rcParams['font.size'] = 10
    plt.rcParams['axes.labelsize'] = 11
    plt.rcParams['axes.titlesize'] = 12
    plt.rcParams['xtick.labelsize'] = 9
    plt.rcParams['ytick.labelsize'] = 9
    plt.rcParams['legend.fontsize'] = 9
    plt.rcParams['figure.titlesize'] = 14


def plot_imr_chart(
    data: pd.DataFrame,
    rules_df: pd.DataFrame,
    limits: Dict[str, float],
    parameter_name: str,
    output_path: str,
    transform: str = 'none',
    spec_limits: Optional[Dict[str, float]] = None,
    title_suffix: str = ''
) -> None:
    """
    Create I-MR (Individual and Moving Range) control chart.

    Parameters
    ----------
    data : pd.DataFrame
        Data with 'date' and 'value' columns.
    rules_df : pd.DataFrame
        Results from rules.apply_control_rules().
    limits : dict
        Control limits from charts.compute_imr_limits().
    parameter_name : str
        Name of the parameter being charted.
    output_path : str
        Path to save the PNG file.
    transform : str, default 'none'
        Transformation applied ('none' or 'log10').
    spec_limits : dict, optional
        Specification limits: {'lower': LSL, 'upper': USL}.
    title_suffix : str, default ''
        Additional text to append to title.
    """
    setup_plot_style()

    # Create figure with two subplots
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(12, 8), sharex=True)

    # Determine point colors based on violations
    colors = [COLORS['out_of_control'] if v else COLORS['in_control']
              for v in rules_df['any_violation']]

    # Upper panel: I-chart (Individual values)
    dates = data['date']
    values = data['value']

    # Plot individual values
    ax1.scatter(dates, values, c=colors, s=50, alpha=0.7, zorder=3, edgecolors='black', linewidths=0.5)
    ax1.plot(dates, values, color='gray', alpha=0.3, linewidth=1, zorder=2)

    # Plot control limits
    ax1.axhline(limits['I_CL'], color=COLORS['center_line'], linestyle='-', linewidth=2, label='Center Line', zorder=1)
    ax1.axhline(limits['I_UCL'], color=COLORS['control_limits'], linestyle='--', linewidth=1.5, label='UCL/LCL', zorder=1)
    ax1.axhline(limits['I_LCL'], color=COLORS['control_limits'], linestyle='--', linewidth=1.5, zorder=1)

    # Plot zone boundaries (optional, for reference)
    sigma = limits['I_sigma']
    cl = limits['I_CL']
    for i in [1, 2]:
        ax1.axhline(cl + i * sigma, color=COLORS['zone_lines'], linestyle=':', linewidth=0.5, alpha=0.5)
        ax1.axhline(cl - i * sigma, color=COLORS['zone_lines'], linestyle=':', linewidth=0.5, alpha=0.5)

    # Plot specification limits if provided
    if spec_limits is not None:
        if 'lower' in spec_limits:
            ax1.axhline(spec_limits['lower'], color=COLORS['spec_limits'], linestyle='-.', linewidth=1.5, label='Spec Limits')
        if 'upper' in spec_limits:
            ax1.axhline(spec_limits['upper'], color=COLORS['spec_limits'], linestyle='-.', linewidth=1.5)

    # Labels and title
    value_label = f"{parameter_name} ({transform})" if transform != 'none' else parameter_name
    ax1.set_ylabel(value_label, fontweight='bold')
    ax1.set_title(f'I-MR Control Chart: {parameter_name} {title_suffix}', fontweight='bold', pad=20)
    ax1.legend(loc='upper left', framealpha=0.9)
    ax1.grid(True, alpha=0.3)

    # Lower panel: MR-chart (Moving Range)
    mr = np.abs(values.diff())

    # Plot moving range
    ax2.scatter(dates[1:], mr[1:], c=colors[1:], s=50, alpha=0.7, zorder=3, edgecolors='black', linewidths=0.5)
    ax2.plot(dates[1:], mr[1:], color='gray', alpha=0.3, linewidth=1, zorder=2)

    # Plot control limits for MR
    ax2.axhline(limits['MR_CL'], color=COLORS['center_line'], linestyle='-', linewidth=2, label='Center Line', zorder=1)
    ax2.axhline(limits['MR_UCL'], color=COLORS['control_limits'], linestyle='--', linewidth=1.5, label='UCL', zorder=1)
    ax2.axhline(limits['MR_LCL'], color=COLORS['control_limits'], linestyle='--', linewidth=1.5, zorder=1)

    # Labels
    ax2.set_ylabel('Moving Range', fontweight='bold')
    ax2.set_xlabel('Date', fontweight='bold')
    ax2.legend(loc='upper left', framealpha=0.9)
    ax2.grid(True, alpha=0.3)

    # Format x-axis dates
    ax2.xaxis.set_major_formatter(mdates.DateFormatter('%Y-%m-%d'))
    ax2.xaxis.set_major_locator(mdates.AutoDateLocator())
    plt.setp(ax2.xaxis.get_majorticklabels(), rotation=45, ha='right')

    # Add statistics text box
    stats_text = (
        f"Baseline Statistics:\n"
        f"n = {limits['n_baseline']}\n"
        f"CL = {limits['I_CL']:.4f}\n"
        f"σ = {limits['I_sigma']:.4f}\n"
        f"UCL = {limits['I_UCL']:.4f}\n"
        f"LCL = {limits['I_LCL']:.4f}"
    )
    ax1.text(0.02, 0.98, stats_text, transform=ax1.transAxes,
             fontsize=8, verticalalignment='top',
             bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5))

    # Add violation count
    n_violations = rules_df['any_violation'].sum()
    if n_violations > 0:
        viol_text = f"Violations: {n_violations} of {len(data)} points"
        ax1.text(0.98, 0.98, viol_text, transform=ax1.transAxes,
                 fontsize=9, verticalalignment='top', horizontalalignment='right',
                 bbox=dict(boxstyle='round', facecolor='red', alpha=0.3),
                 color='darkred', fontweight='bold')

    plt.tight_layout()
    plt.savefig(output_path, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"I-MR chart saved to: {output_path}")


def plot_ewma_chart(
    data: pd.DataFrame,
    rules_df: pd.DataFrame,
    parameter_name: str,
    output_path: str,
    transform: str = 'none',
    spec_limits: Optional[Dict[str, float]] = None,
    title_suffix: str = ''
) -> None:
    """
    Create EWMA control chart.

    Parameters
    ----------
    data : pd.DataFrame
        Data from charts.compute_ewma() with EWMA columns.
    rules_df : pd.DataFrame
        Results from rules.apply_control_rules() applied to EWMA values.
    parameter_name : str
        Name of the parameter being charted.
    output_path : str
        Path to save the PNG file.
    transform : str, default 'none'
        Transformation applied ('none' or 'log10').
    spec_limits : dict, optional
        Specification limits: {'lower': LSL, 'upper': USL}.
    title_suffix : str, default ''
        Additional text to append to title.
    """
    setup_plot_style()

    fig, ax = plt.subplots(figsize=(12, 6))

    dates = data['date']
    values = data['value']
    ewma = data['EWMA']
    ucl = data['EWMA_UCL']
    lcl = data['EWMA_LCL']
    cl = data['EWMA_CL']

    # Determine point colors
    colors = [COLORS['out_of_control'] if v else COLORS['in_control']
              for v in rules_df['any_violation']]

    # Plot original values (faint)
    ax.scatter(dates, values, c='lightgray', s=30, alpha=0.5, label='Original Values', zorder=2)

    # Plot EWMA values
    ax.scatter(dates, ewma, c=colors, s=60, alpha=0.8, zorder=4, edgecolors='black', linewidths=0.5)
    ax.plot(dates, ewma, color=COLORS['in_control'], linewidth=2, alpha=0.7, label='EWMA', zorder=3)

    # Plot control limits (time-varying)
    ax.plot(dates, ucl, color=COLORS['control_limits'], linestyle='--', linewidth=1.5, label='UCL/LCL', zorder=1)
    ax.plot(dates, lcl, color=COLORS['control_limits'], linestyle='--', linewidth=1.5, zorder=1)

    # Plot center line
    ax.axhline(cl.iloc[0], color=COLORS['center_line'], linestyle='-', linewidth=2, label='Center Line', zorder=1)

    # Plot specification limits if provided
    if spec_limits is not None:
        if 'lower' in spec_limits:
            ax.axhline(spec_limits['lower'], color=COLORS['spec_limits'], linestyle='-.', linewidth=1.5, label='Spec Limits')
        if 'upper' in spec_limits:
            ax.axhline(spec_limits['upper'], color=COLORS['spec_limits'], linestyle='-.', linewidth=1.5)

    # Labels and title
    value_label = f"{parameter_name} ({transform})" if transform != 'none' else parameter_name
    ax.set_ylabel(value_label, fontweight='bold')
    ax.set_xlabel('Date', fontweight='bold')
    ax.set_title(f'EWMA Control Chart: {parameter_name} {title_suffix}', fontweight='bold', pad=20)
    ax.legend(loc='upper left', framealpha=0.9)
    ax.grid(True, alpha=0.3)

    # Format x-axis dates
    ax.xaxis.set_major_formatter(mdates.DateFormatter('%Y-%m-%d'))
    ax.xaxis.set_major_locator(mdates.AutoDateLocator())
    plt.setp(ax.xaxis.get_majorticklabels(), rotation=45, ha='right')

    # Add statistics text box
    lambda_val = data.attrs.get('lambda', 'N/A')
    L_val = data.attrs.get('L', 'N/A')
    target = data.attrs.get('target', 'N/A')
    sigma = data.attrs.get('sigma', 'N/A')

    stats_text = (
        f"EWMA Parameters:\n"
        f"λ = {lambda_val}\n"
        f"L = {L_val}\n"
        f"Target = {target:.4f}\n"
        f"σ = {sigma:.4f}"
    )
    ax.text(0.02, 0.98, stats_text, transform=ax.transAxes,
            fontsize=8, verticalalignment='top',
            bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5))

    # Add violation count
    n_violations = rules_df['any_violation'].sum()
    if n_violations > 0:
        viol_text = f"Violations: {n_violations} of {len(data)} points"
        ax.text(0.98, 0.98, viol_text, transform=ax.transAxes,
                fontsize=9, verticalalignment='top', horizontalalignment='right',
                bbox=dict(boxstyle='round', facecolor='red', alpha=0.3),
                color='darkred', fontweight='bold')

    plt.tight_layout()
    plt.savefig(output_path, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"EWMA chart saved to: {output_path}")


def plot_cusum_chart(
    data: pd.DataFrame,
    parameter_name: str,
    output_path: str,
    transform: str = 'none',
    title_suffix: str = ''
) -> None:
    """
    Create CUSUM control chart.

    Parameters
    ----------
    data : pd.DataFrame
        Data from charts.compute_cusum() with CUSUM columns.
    parameter_name : str
        Name of the parameter being charted.
    output_path : str
        Path to save the PNG file.
    transform : str, default 'none'
        Transformation applied ('none' or 'log10').
    title_suffix : str, default ''
        Additional text to append to title.
    """
    setup_plot_style()

    fig, ax = plt.subplots(figsize=(12, 6))

    dates = data['date']
    c_plus = data['C_plus']
    c_minus = data['C_minus']
    h = data['CUSUM_UCL'].iloc[0]
    ooc = data['CUSUM_OOC']

    # Determine point colors
    colors_plus = [COLORS['out_of_control'] if v else COLORS['in_control'] for v in ooc]
    colors_minus = colors_plus  # Same violations apply to both

    # Plot C+ (upper CUSUM)
    ax.plot(dates, c_plus, color='blue', linewidth=2, alpha=0.7, label='C+ (Upper CUSUM)', zorder=3)
    ax.scatter(dates, c_plus, c=colors_plus, s=50, alpha=0.7, zorder=4, edgecolors='black', linewidths=0.5)

    # Plot C- (lower CUSUM)
    ax.plot(dates, -c_minus, color='green', linewidth=2, alpha=0.7, label='C- (Lower CUSUM)', zorder=3)
    ax.scatter(dates, -c_minus, c=colors_minus, s=50, alpha=0.7, zorder=4, edgecolors='black', linewidths=0.5)

    # Plot decision limits
    ax.axhline(h, color=COLORS['control_limits'], linestyle='--', linewidth=1.5, label='Decision Limits (±h)', zorder=1)
    ax.axhline(-h, color=COLORS['control_limits'], linestyle='--', linewidth=1.5, zorder=1)
    ax.axhline(0, color=COLORS['center_line'], linestyle='-', linewidth=2, label='Center Line', zorder=1)

    # Labels and title
    value_label = f"{parameter_name} ({transform})" if transform != 'none' else parameter_name
    ax.set_ylabel(f'Cumulative Sum', fontweight='bold')
    ax.set_xlabel('Date', fontweight='bold')
    ax.set_title(f'CUSUM Control Chart: {parameter_name} {title_suffix}', fontweight='bold', pad=20)
    ax.legend(loc='upper left', framealpha=0.9)
    ax.grid(True, alpha=0.3)

    # Format x-axis dates
    ax.xaxis.set_major_formatter(mdates.DateFormatter('%Y-%m-%d'))
    ax.xaxis.set_major_locator(mdates.AutoDateLocator())
    plt.setp(ax.xaxis.get_majorticklabels(), rotation=45, ha='right')

    # Add statistics text box
    k_val = data.attrs.get('k', 'N/A')
    h_val = data.attrs.get('h', 'N/A')
    target = data.attrs.get('target', 'N/A')
    sigma = data.attrs.get('sigma', 'N/A')

    stats_text = (
        f"CUSUM Parameters:\n"
        f"k = {k_val}\n"
        f"h = {h_val}\n"
        f"Target = {target:.4f}\n"
        f"σ = {sigma:.4f}"
    )
    ax.text(0.02, 0.98, stats_text, transform=ax.transAxes,
            fontsize=8, verticalalignment='top',
            bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5))

    # Add violation count
    n_violations = ooc.sum()
    if n_violations > 0:
        viol_text = f"Violations: {n_violations} of {len(data)} points"
        ax.text(0.98, 0.98, viol_text, transform=ax.transAxes,
                fontsize=9, verticalalignment='top', horizontalalignment='right',
                bbox=dict(boxstyle='round', facecolor='red', alpha=0.3),
                color='darkred', fontweight='bold')

    plt.tight_layout()
    plt.savefig(output_path, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"CUSUM chart saved to: {output_path}")


def generate_summary_report(
    parameter_name: str,
    baseline_stats: Dict[str, Any],
    violation_summary: Dict[str, Any],
    output_path: str,
    chart_type: str = 'I-MR',
    transform: str = 'none',
    date_range: Optional[tuple] = None
) -> None:
    """
    Generate a text/markdown summary report.

    Parameters
    ----------
    parameter_name : str
        Name of the parameter.
    baseline_stats : dict
        Baseline statistics (control limits, etc.).
    violation_summary : dict
        Summary from rules.summarize_violations().
    output_path : str
        Path to save the report (.txt or .md).
    chart_type : str, default 'I-MR'
        Type of control chart.
    transform : str, default 'none'
        Transformation applied.
    date_range : tuple, optional
        (start_date, end_date) for the report.
    """
    lines = []
    lines.append("=" * 70)
    lines.append(f"CONTROL CHART SUMMARY REPORT")
    lines.append("=" * 70)
    lines.append("")
    lines.append(f"Parameter: {parameter_name}")
    lines.append(f"Chart Type: {chart_type}")
    lines.append(f"Transformation: {transform}")
    lines.append(f"Report Generated: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")

    if date_range is not None:
        lines.append(f"Date Range: {date_range[0]} to {date_range[1]}")

    lines.append("")
    lines.append("-" * 70)
    lines.append("BASELINE STATISTICS")
    lines.append("-" * 70)

    if chart_type == 'I-MR':
        lines.append(f"Number of baseline points: {baseline_stats.get('n_baseline', 'N/A')}")
        lines.append(f"Center Line (CL): {baseline_stats.get('I_CL', 'N/A'):.6f}")
        lines.append(f"Process Std Dev (σ): {baseline_stats.get('I_sigma', 'N/A'):.6f}")
        lines.append(f"Upper Control Limit (UCL): {baseline_stats.get('I_UCL', 'N/A'):.6f}")
        lines.append(f"Lower Control Limit (LCL): {baseline_stats.get('I_LCL', 'N/A'):.6f}")
        lines.append(f"MR Center Line: {baseline_stats.get('MR_CL', 'N/A'):.6f}")
        lines.append(f"MR Upper Control Limit: {baseline_stats.get('MR_UCL', 'N/A'):.6f}")

    lines.append("")
    lines.append("-" * 70)
    lines.append("CONTROL RULE VIOLATIONS")
    lines.append("-" * 70)
    lines.append(f"Total data points analyzed: {violation_summary['n_total']}")
    lines.append(f"Points with violations: {violation_summary['n_violations']} "
                 f"({violation_summary['pct_violations']:.1f}%)")
    lines.append("")

    if violation_summary['n_violations'] > 0:
        lines.append("Violations by rule:")
        for rule, count in violation_summary['violations_by_rule'].items():
            if count > 0:
                import rules
                rule_desc = rules._get_rule_description(rule)
                lines.append(f"  - {rule_desc}: {count} violation(s)")
        lines.append("")
        lines.append("INTERPRETATION:")
        lines.append("  The process shows evidence of special cause variation.")
        lines.append("  Investigation is recommended to identify root causes.")
    else:
        lines.append("No control rule violations detected.")
        lines.append("")
        lines.append("INTERPRETATION:")
        lines.append("  The process appears to be in statistical control.")
        lines.append("  Only common cause variation is present.")

    lines.append("")
    lines.append("=" * 70)
    lines.append("RECOMMENDATIONS")
    lines.append("=" * 70)

    if violation_summary['n_violations'] > 0:
        lines.append("1. Investigate special causes for out-of-control points")
        lines.append("2. Review batch records, analyst notes, and instrument logs")
        lines.append("3. Consider recalculating control limits if process has shifted")
        lines.append("4. Document corrective actions in quality management system")
    else:
        lines.append("1. Continue routine monitoring of the process")
        lines.append("2. Maintain current operating procedures")
        lines.append("3. Review control limits periodically (e.g., annually)")

    lines.append("")
    lines.append("=" * 70)
    lines.append(f"End of Report")
    lines.append("=" * 70)

    # Write to file
    report_text = '\n'.join(lines)
    with open(output_path, 'w') as f:
        f.write(report_text)

    print(f"Summary report saved to: {output_path}")
