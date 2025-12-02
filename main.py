#!/usr/bin/env python3
"""
Pharmaceutical Control Chart Application - Main Entry Point

This application implements statistical process control charts for analytical
methods used in GMP-like pharmaceutical environments.

Supported chart types:
- I-MR (Individual and Moving Range)
- Xbar-R (Average and Range)
- EWMA (Exponentially Weighted Moving Average)
- CUSUM (Cumulative Sum)

Conforms to ICH Q2(R2), ICH Q14, and USP <1032>/<1033>/<1034> guidance.

Usage:
    python main.py --data examples/assay_data_example.csv \\
                   --config config/control_chart_config.yml \\
                   --parameter potency \\
                   --start-date 2025-01-01 \\
                   --end-date 2025-02-28 \\
                   --output-dir output

Author: Biostatistics & Data Science
"""

import argparse
import sys
from pathlib import Path
from datetime import datetime

# Add src directory to path
sys.path.insert(0, str(Path(__file__).parent / 'src'))

from data_io import (
    load_assay_data,
    load_config,
    get_parameter_config,
    filter_data_by_parameter,
    apply_transform,
    export_summary_table
)
from charts import (
    select_baseline,
    compute_imr_limits,
    compute_xbar_r_limits,
    compute_ewma,
    compute_cusum,
    compute_process_capability
)
from rules import (
    apply_control_rules,
    summarize_violations,
    format_violation_report
)
from plotting import (
    plot_imr_chart,
    plot_ewma_chart,
    plot_cusum_chart,
    generate_summary_report
)


def main():
    """Main application entry point."""
    # Parse command-line arguments
    parser = argparse.ArgumentParser(
        description='Pharmaceutical Control Chart Application',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Generate I-MR chart for potency
  python main.py --data examples/assay_data_example.csv \\
                 --config config/control_chart_config.yml \\
                 --parameter potency

  # Generate EWMA chart for slope with specific date range
  python main.py --data examples/assay_data_example.csv \\
                 --config config/control_chart_config.yml \\
                 --parameter slope \\
                 --start-date 2025-01-01 \\
                 --end-date 2025-02-28

  # Generate all charts for all configured parameters
  python main.py --data examples/assay_data_example.csv \\
                 --config config/control_chart_config.yml \\
                 --all-parameters

For more information, see README.md
        """
    )

    parser.add_argument(
        '--data',
        required=True,
        help='Path to CSV file containing assay data'
    )

    parser.add_argument(
        '--config',
        required=True,
        help='Path to YAML configuration file'
    )

    parser.add_argument(
        '--parameter',
        help='Parameter name to analyze (e.g., potency, slope, EC50)'
    )

    parser.add_argument(
        '--all-parameters',
        action='store_true',
        help='Process all parameters in config file'
    )

    parser.add_argument(
        '--start-date',
        help='Start date for analysis (YYYY-MM-DD format). If not specified, uses all data.'
    )

    parser.add_argument(
        '--end-date',
        help='End date for analysis (YYYY-MM-DD format). If not specified, uses all data.'
    )

    parser.add_argument(
        '--output-dir',
        default='output',
        help='Directory for output files (default: output)'
    )

    parser.add_argument(
        '--verbose',
        action='store_true',
        help='Enable verbose output'
    )

    args = parser.parse_args()

    # Validate arguments
    if not args.parameter and not args.all_parameters:
        parser.error("Must specify either --parameter or --all-parameters")

    # Create output directory
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    print("=" * 70)
    print("PHARMACEUTICAL CONTROL CHART APPLICATION")
    print("=" * 70)
    print(f"Started: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    print()

    try:
        # Load data
        print(f"Loading data from: {args.data}")
        data = load_assay_data(args.data)
        print(f"  ✓ Loaded {len(data)} records")
        print(f"  ✓ Parameters found: {list(data['parameter_name'].unique())}")
        print()

        # Load configuration
        print(f"Loading configuration from: {args.config}")
        config = load_config(args.config)
        configured_params = [p['parameter_name'] for p in config['parameters']]
        print(f"  ✓ Configured parameters: {configured_params}")
        print()

        # Determine which parameters to process
        if args.all_parameters:
            parameters_to_process = configured_params
        else:
            parameters_to_process = [args.parameter]

        # Process each parameter
        for param_name in parameters_to_process:
            print("-" * 70)
            print(f"Processing parameter: {param_name}")
            print("-" * 70)

            try:
                process_parameter(
                    data=data,
                    config=config,
                    parameter_name=param_name,
                    start_date=args.start_date,
                    end_date=args.end_date,
                    output_dir=output_dir,
                    verbose=args.verbose
                )
                print(f"✓ Successfully processed {param_name}")
                print()

            except Exception as e:
                print(f"✗ Error processing {param_name}: {str(e)}")
                if args.verbose:
                    import traceback
                    traceback.print_exc()
                print()
                continue

        print("=" * 70)
        print(f"Completed: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
        print(f"Output files saved to: {output_dir.absolute()}")
        print("=" * 70)

    except Exception as e:
        print(f"✗ FATAL ERROR: {str(e)}")
        if args.verbose:
            import traceback
            traceback.print_exc()
        sys.exit(1)


def process_parameter(
    data,
    config,
    parameter_name,
    start_date=None,
    end_date=None,
    output_dir=None,
    verbose=False
):
    """
    Process a single parameter: compute control limits, apply rules, generate charts.

    Parameters
    ----------
    data : pd.DataFrame
        Full assay data.
    config : dict
        Configuration dictionary.
    parameter_name : str
        Name of parameter to process.
    start_date : str, optional
        Start date for analysis.
    end_date : str, optional
        End date for analysis.
    output_dir : Path, optional
        Output directory.
    verbose : bool, default False
        Enable verbose output.
    """
    # Get parameter configuration
    param_config = get_parameter_config(config, parameter_name)
    chart_type = param_config['chart_type']
    transform = param_config.get('transform', 'none')

    if verbose:
        print(f"  Chart type: {chart_type}")
        print(f"  Transform: {transform}")

    # Filter data for this parameter
    param_data = filter_data_by_parameter(
        data,
        parameter_name,
        start_date=start_date,
        end_date=end_date,
        include_invalid=False
    )

    print(f"  Data points: {len(param_data)}")

    # Apply transformation if specified
    if transform != 'none':
        param_data['value'] = apply_transform(param_data['value'], transform)
        if verbose:
            print(f"  Applied {transform} transformation")

    # Select baseline data
    baseline_start = param_config.get('baseline_start_date')
    baseline_end = param_config.get('baseline_end_date')
    min_baseline = param_config.get('min_baseline_points', 20)

    baseline_data = select_baseline(
        param_data,
        start_date=baseline_start,
        end_date=baseline_end,
        min_points=min_baseline
    )

    print(f"  Baseline points: {len(baseline_data)}")

    # Generate chart based on type
    if chart_type == 'I-MR':
        process_imr_chart(
            param_data=param_data,
            baseline_data=baseline_data,
            param_config=param_config,
            parameter_name=parameter_name,
            transform=transform,
            output_dir=output_dir,
            start_date=start_date,
            end_date=end_date,
            verbose=verbose
        )

    elif chart_type == 'EWMA':
        process_ewma_chart(
            param_data=param_data,
            baseline_data=baseline_data,
            param_config=param_config,
            parameter_name=parameter_name,
            transform=transform,
            output_dir=output_dir,
            start_date=start_date,
            end_date=end_date,
            verbose=verbose
        )

    elif chart_type == 'CUSUM':
        process_cusum_chart(
            param_data=param_data,
            baseline_data=baseline_data,
            param_config=param_config,
            parameter_name=parameter_name,
            transform=transform,
            output_dir=output_dir,
            start_date=start_date,
            end_date=end_date,
            verbose=verbose
        )

    elif chart_type == 'XBAR-R':
        print(f"  WARNING: XBAR-R charts require subgrouped data.")
        print(f"  This feature is not yet fully implemented in this version.")
        print(f"  Please use I-MR charts for individual measurements.")

    else:
        raise ValueError(f"Unsupported chart type: {chart_type}")


def process_imr_chart(
    param_data,
    baseline_data,
    param_config,
    parameter_name,
    transform,
    output_dir,
    start_date=None,
    end_date=None,
    verbose=False
):
    """Process I-MR chart."""
    # Compute control limits from baseline
    limits = compute_imr_limits(baseline_data['value'])

    if verbose:
        print(f"  Control limits computed:")
        print(f"    CL = {limits['I_CL']:.6f}")
        print(f"    UCL = {limits['I_UCL']:.6f}")
        print(f"    LCL = {limits['I_LCL']:.6f}")

    # Apply control rules
    rules_config = param_config.get('rules', {'rule1_3sigma': True})
    rules_df = apply_control_rules(
        param_data['value'],
        center_line=limits['I_CL'],
        ucl=limits['I_UCL'],
        lcl=limits['I_LCL'],
        sigma=limits['I_sigma'],
        rules_config=rules_config
    )

    # Summarize violations
    violation_summary = summarize_violations(rules_df)
    print(f"  Violations: {violation_summary['n_violations']} of {violation_summary['n_total']} points")

    # Generate filename
    date_str = f"{start_date or 'all'}_{end_date or 'all'}"
    safe_param = parameter_name.replace(' ', '_').replace('/', '-')
    chart_filename = f"{safe_param}_I-MR_{date_str}.png"
    report_filename = f"{safe_param}_I-MR_{date_str}_report.txt"

    # Plot I-MR chart
    spec_limits = None
    if 'spec_lower' in param_config or 'spec_upper' in param_config:
        spec_limits = {}
        if 'spec_lower' in param_config:
            spec_limits['lower'] = param_config['spec_lower']
        if 'spec_upper' in param_config:
            spec_limits['upper'] = param_config['spec_upper']

    plot_imr_chart(
        data=param_data,
        rules_df=rules_df,
        limits=limits,
        parameter_name=parameter_name,
        output_path=str(output_dir / chart_filename),
        transform=transform,
        spec_limits=spec_limits
    )

    # Generate summary report
    generate_summary_report(
        parameter_name=parameter_name,
        baseline_stats=limits,
        violation_summary=violation_summary,
        output_path=str(output_dir / report_filename),
        chart_type='I-MR',
        transform=transform,
        date_range=(start_date, end_date)
    )


def process_ewma_chart(
    param_data,
    baseline_data,
    param_config,
    parameter_name,
    transform,
    output_dir,
    start_date=None,
    end_date=None,
    verbose=False
):
    """Process EWMA chart."""
    # Get EWMA parameters
    lambda_ = param_config.get('ewma_lambda', 0.2)
    L = param_config.get('ewma_L', 3.0)

    # Compute baseline statistics
    target = baseline_data['value'].mean()
    mr = baseline_data['value'].diff().abs()
    sigma = mr.mean() / 1.128  # d2 for n=2

    if verbose:
        print(f"  EWMA parameters: λ={lambda_}, L={L}")
        print(f"  Target = {target:.6f}, σ = {sigma:.6f}")

    # Compute EWMA for full dataset
    ewma_data = compute_ewma(
        param_data,
        lambda_=lambda_,
        target=target,
        sigma=sigma,
        L=L
    )

    # Apply control rules to EWMA values
    rules_config = param_config.get('rules', {'rule1_3sigma': True})

    # For EWMA, we check against time-varying limits
    # Simplified: use asymptotic limits for rule checking
    asymptotic_se = sigma * (lambda_ / (2 - lambda_)) ** 0.5
    ucl_asymptotic = target + L * asymptotic_se
    lcl_asymptotic = target - L * asymptotic_se

    rules_df = apply_control_rules(
        ewma_data['EWMA'],
        center_line=target,
        ucl=ucl_asymptotic,
        lcl=lcl_asymptotic,
        sigma=asymptotic_se,
        rules_config=rules_config
    )

    # Summarize violations
    violation_summary = summarize_violations(rules_df)
    print(f"  Violations: {violation_summary['n_violations']} of {violation_summary['n_total']} points")

    # Generate filename
    date_str = f"{start_date or 'all'}_{end_date or 'all'}"
    safe_param = parameter_name.replace(' ', '_').replace('/', '-')
    chart_filename = f"{safe_param}_EWMA_{date_str}.png"
    report_filename = f"{safe_param}_EWMA_{date_str}_report.txt"

    # Plot EWMA chart
    spec_limits = None
    if 'spec_lower' in param_config or 'spec_upper' in param_config:
        spec_limits = {}
        if 'spec_lower' in param_config:
            spec_limits['lower'] = param_config['spec_lower']
        if 'spec_upper' in param_config:
            spec_limits['upper'] = param_config['spec_upper']

    plot_ewma_chart(
        data=ewma_data,
        rules_df=rules_df,
        parameter_name=parameter_name,
        output_path=str(output_dir / chart_filename),
        transform=transform,
        spec_limits=spec_limits
    )

    # Generate summary report
    baseline_stats = {
        'target': target,
        'sigma': sigma,
        'lambda': lambda_,
        'L': L
    }

    generate_summary_report(
        parameter_name=parameter_name,
        baseline_stats=baseline_stats,
        violation_summary=violation_summary,
        output_path=str(output_dir / report_filename),
        chart_type='EWMA',
        transform=transform,
        date_range=(start_date, end_date)
    )


def process_cusum_chart(
    param_data,
    baseline_data,
    param_config,
    parameter_name,
    transform,
    output_dir,
    start_date=None,
    end_date=None,
    verbose=False
):
    """Process CUSUM chart."""
    # Get CUSUM parameters
    k = param_config.get('cusum_k', 0.5)
    h = param_config.get('cusum_h', 4.0)
    cusum_type = param_config.get('cusum_type', 'two-sided')

    # Compute baseline statistics
    target = baseline_data['value'].mean()
    mr = baseline_data['value'].diff().abs()
    sigma = mr.mean() / 1.128  # d2 for n=2

    if verbose:
        print(f"  CUSUM parameters: k={k}, h={h}, type={cusum_type}")
        print(f"  Target = {target:.6f}, σ = {sigma:.6f}")

    # Compute CUSUM for full dataset
    cusum_data = compute_cusum(
        param_data,
        target=target,
        sigma=sigma,
        k=k,
        h=h,
        cusum_type=cusum_type
    )

    # Count violations
    n_violations = cusum_data['CUSUM_OOC'].sum()
    print(f"  Violations: {n_violations} of {len(cusum_data)} points")

    # Generate filename
    date_str = f"{start_date or 'all'}_{end_date or 'all'}"
    safe_param = parameter_name.replace(' ', '_').replace('/', '-')
    chart_filename = f"{safe_param}_CUSUM_{date_str}.png"
    report_filename = f"{safe_param}_CUSUM_{date_str}_report.txt"

    # Plot CUSUM chart
    plot_cusum_chart(
        data=cusum_data,
        parameter_name=parameter_name,
        output_path=str(output_dir / chart_filename),
        transform=transform
    )

    # Generate summary report (simplified for CUSUM)
    baseline_stats = {
        'target': target,
        'sigma': sigma,
        'k': k,
        'h': h
    }

    violation_summary = {
        'n_total': len(cusum_data),
        'n_violations': int(n_violations),
        'pct_violations': 100 * n_violations / len(cusum_data),
        'violations_by_rule': {'CUSUM_OOC': int(n_violations)},
        'first_violation_index': None
    }

    if n_violations > 0:
        violation_summary['first_violation_index'] = cusum_data[cusum_data['CUSUM_OOC']].index[0]

    generate_summary_report(
        parameter_name=parameter_name,
        baseline_stats=baseline_stats,
        violation_summary=violation_summary,
        output_path=str(output_dir / report_filename),
        chart_type='CUSUM',
        transform=transform,
        date_range=(start_date, end_date)
    )


if __name__ == '__main__':
    main()
