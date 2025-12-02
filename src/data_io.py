"""
Data I/O Module for Pharmaceutical Control Chart Application

This module handles loading and validating assay data from CSV files or LIMS exports.
Designed for GMP-like environments with strict data integrity requirements.

Author: Biostatistics & Data Science
Compliance: ICH Q2(R2), ICH Q14, USP <1032>/<1033>/<1034>
"""

import pandas as pd
import numpy as np
import yaml
from pathlib import Path
from typing import Optional, Dict, Any, List
from datetime import datetime


class DataLoadError(Exception):
    """Custom exception for data loading errors."""
    pass


class ConfigLoadError(Exception):
    """Custom exception for configuration loading errors."""
    pass


def load_assay_data(
    path: str,
    required_columns: Optional[List[str]] = None,
    date_column: str = 'date',
    validate: bool = True
) -> pd.DataFrame:
    """
    Load assay data from a CSV file with comprehensive validation.

    This function is designed to handle LIMS exports and assay data files commonly
    used in pharmaceutical QC laboratories. It ensures data integrity and provides
    clear error messages for troubleshooting.

    Parameters
    ----------
    path : str
        Path to the CSV file containing assay data.
    required_columns : list of str, optional
        Additional required columns beyond the defaults.
        Default required: ['date', 'parameter_name', 'value']
    date_column : str, default 'date'
        Name of the column containing date/time information.
    validate : bool, default True
        Whether to perform validation checks on the loaded data.

    Returns
    -------
    pd.DataFrame
        Validated DataFrame with properly typed columns.
        - date: datetime64[ns]
        - parameter_name: str (category for efficiency)
        - value: float64
        - is_valid: bool (defaults to True if not present)

    Raises
    ------
    DataLoadError
        If file not found, required columns missing, or validation fails.

    Examples
    --------
    >>> df = load_assay_data('examples/assay_data_example.csv')
    >>> print(df.head())
    >>> print(df.dtypes)

    Notes
    -----
    Optional columns that will be used if present:
    - batch_id: Batch/lot identifier
    - analyst: Analyst name
    - instrument: Instrument ID
    - reagent_lot: Reagent lot number
    - is_valid: Boolean flag for excluding invalid runs
    """
    # Validate path exists
    file_path = Path(path)
    if not file_path.exists():
        raise DataLoadError(f"File not found: {path}")

    # Define required columns
    base_required = ['date', 'parameter_name', 'value']
    if required_columns is not None:
        base_required.extend(required_columns)

    # Load CSV
    try:
        df = pd.read_csv(path)
    except Exception as e:
        raise DataLoadError(f"Error reading CSV file: {str(e)}")

    # Check for required columns
    missing_cols = set(base_required) - set(df.columns)
    if missing_cols:
        raise DataLoadError(
            f"Missing required columns: {missing_cols}. "
            f"Available columns: {list(df.columns)}"
        )

    # Parse date column
    try:
        df[date_column] = pd.to_datetime(df[date_column])
    except Exception as e:
        raise DataLoadError(
            f"Error parsing date column '{date_column}': {str(e)}. "
            f"Ensure dates are in a recognized format (e.g., YYYY-MM-DD)."
        )

    # Ensure value is numeric
    try:
        df['value'] = pd.to_numeric(df['value'], errors='coerce')
    except Exception as e:
        raise DataLoadError(f"Error converting 'value' column to numeric: {str(e)}")

    # Check for NaN values after conversion
    if df['value'].isna().any():
        n_nan = df['value'].isna().sum()
        raise DataLoadError(
            f"Found {n_nan} non-numeric values in 'value' column. "
            f"All values must be numeric."
        )

    # Convert parameter_name to category for memory efficiency
    df['parameter_name'] = df['parameter_name'].astype('category')

    # Add is_valid column if not present (default to True)
    if 'is_valid' not in df.columns:
        df['is_valid'] = True
    else:
        # Ensure is_valid is boolean
        df['is_valid'] = df['is_valid'].astype(bool)

    # Sort by date and parameter for consistent processing
    df = df.sort_values(['parameter_name', date_column]).reset_index(drop=True)

    # Validation checks
    if validate:
        _validate_data(df)

    return df


def _validate_data(df: pd.DataFrame) -> None:
    """
    Perform validation checks on loaded data.

    Parameters
    ----------
    df : pd.DataFrame
        DataFrame to validate.

    Raises
    ------
    DataLoadError
        If validation fails.
    """
    # Check for empty DataFrame
    if len(df) == 0:
        raise DataLoadError("DataFrame is empty.")

    # Check for duplicate entries (same date, parameter, and batch if present)
    if 'batch_id' in df.columns:
        dup_cols = ['date', 'parameter_name', 'batch_id']
    else:
        dup_cols = ['date', 'parameter_name']

    duplicates = df.duplicated(subset=dup_cols, keep=False)
    if duplicates.any():
        n_dup = duplicates.sum()
        print(f"WARNING: Found {n_dup} potential duplicate entries. "
              f"Check data for repeated measurements.")

    # Check for reasonable date range (not in distant past or future)
    min_date = df['date'].min()
    max_date = df['date'].max()
    now = pd.Timestamp.now()

    if min_date < pd.Timestamp('2000-01-01'):
        raise DataLoadError(
            f"Minimum date {min_date} is before 2000. Check date formatting."
        )

    if max_date > now + pd.Timedelta(days=365):
        raise DataLoadError(
            f"Maximum date {max_date} is more than 1 year in the future. "
            f"Check date formatting."
        )


def load_config(path: str) -> Dict[str, Any]:
    """
    Load control chart configuration from YAML file.

    Parameters
    ----------
    path : str
        Path to YAML configuration file.

    Returns
    -------
    dict
        Configuration dictionary with parameter settings.

    Raises
    ------
    ConfigLoadError
        If file not found or invalid YAML format.

    Examples
    --------
    >>> config = load_config('config/control_chart_config.yml')
    >>> params = config['parameters']
    """
    file_path = Path(path)
    if not file_path.exists():
        raise ConfigLoadError(f"Configuration file not found: {path}")

    try:
        with open(path, 'r') as f:
            config = yaml.safe_load(f)
    except yaml.YAMLError as e:
        raise ConfigLoadError(f"Error parsing YAML file: {str(e)}")
    except Exception as e:
        raise ConfigLoadError(f"Error reading configuration file: {str(e)}")

    # Validate configuration structure
    if 'parameters' not in config:
        raise ConfigLoadError("Configuration must contain 'parameters' section.")

    if not isinstance(config['parameters'], list):
        raise ConfigLoadError("'parameters' must be a list.")

    # Validate each parameter configuration
    for i, param_config in enumerate(config['parameters']):
        _validate_parameter_config(param_config, i)

    return config


def _validate_parameter_config(param_config: Dict[str, Any], index: int) -> None:
    """
    Validate a single parameter configuration.

    Parameters
    ----------
    param_config : dict
        Parameter configuration dictionary.
    index : int
        Index in the parameters list (for error messages).

    Raises
    ------
    ConfigLoadError
        If configuration is invalid.
    """
    required_fields = ['parameter_name', 'chart_type']

    for field in required_fields:
        if field not in param_config:
            raise ConfigLoadError(
                f"Parameter at index {index} missing required field: '{field}'"
            )

    # Validate chart type
    valid_chart_types = ['I-MR', 'XBAR-R', 'EWMA', 'CUSUM']
    chart_type = param_config['chart_type']
    if chart_type not in valid_chart_types:
        raise ConfigLoadError(
            f"Invalid chart_type '{chart_type}' for parameter "
            f"'{param_config['parameter_name']}'. "
            f"Valid types: {valid_chart_types}"
        )

    # Validate transform
    if 'transform' in param_config:
        valid_transforms = ['none', 'log10']
        if param_config['transform'] not in valid_transforms:
            raise ConfigLoadError(
                f"Invalid transform '{param_config['transform']}' for parameter "
                f"'{param_config['parameter_name']}'. "
                f"Valid transforms: {valid_transforms}"
            )


def get_parameter_config(config: Dict[str, Any], parameter_name: str) -> Dict[str, Any]:
    """
    Get configuration for a specific parameter.

    Parameters
    ----------
    config : dict
        Full configuration dictionary.
    parameter_name : str
        Name of the parameter.

    Returns
    -------
    dict
        Configuration for the specified parameter.

    Raises
    ------
    ConfigLoadError
        If parameter not found in configuration.
    """
    for param_config in config['parameters']:
        if param_config['parameter_name'] == parameter_name:
            return param_config

    available = [p['parameter_name'] for p in config['parameters']]
    raise ConfigLoadError(
        f"Parameter '{parameter_name}' not found in configuration. "
        f"Available parameters: {available}"
    )


def filter_data_by_parameter(
    df: pd.DataFrame,
    parameter_name: str,
    start_date: Optional[str] = None,
    end_date: Optional[str] = None,
    include_invalid: bool = False
) -> pd.DataFrame:
    """
    Filter assay data for a specific parameter and date range.

    Parameters
    ----------
    df : pd.DataFrame
        Full assay data DataFrame.
    parameter_name : str
        Name of the parameter to filter.
    start_date : str, optional
        Start date (inclusive) in YYYY-MM-DD format.
    end_date : str, optional
        End date (inclusive) in YYYY-MM-DD format.
    include_invalid : bool, default False
        Whether to include data points marked as invalid.

    Returns
    -------
    pd.DataFrame
        Filtered DataFrame.

    Raises
    ------
    DataLoadError
        If parameter not found or no data in date range.
    """
    # Check if parameter exists
    if parameter_name not in df['parameter_name'].values:
        available = df['parameter_name'].unique()
        raise DataLoadError(
            f"Parameter '{parameter_name}' not found in data. "
            f"Available parameters: {list(available)}"
        )

    # Filter by parameter
    filtered = df[df['parameter_name'] == parameter_name].copy()

    # Filter by validity flag
    if not include_invalid:
        filtered = filtered[filtered['is_valid']].copy()

    # Filter by date range
    if start_date is not None:
        start_dt = pd.to_datetime(start_date)
        filtered = filtered[filtered['date'] >= start_dt]

    if end_date is not None:
        end_dt = pd.to_datetime(end_date)
        filtered = filtered[filtered['date'] <= end_dt]

    # Check if any data remains
    if len(filtered) == 0:
        raise DataLoadError(
            f"No data found for parameter '{parameter_name}' "
            f"in the specified date range."
        )

    return filtered.reset_index(drop=True)


def apply_transform(values: pd.Series, transform: str) -> pd.Series:
    """
    Apply transformation to data values.

    Transformations are often needed for analytical data that follows
    log-normal distributions (e.g., EC50, IC50, potency at low levels).

    Parameters
    ----------
    values : pd.Series
        Original values.
    transform : str
        Type of transform: 'none' or 'log10'.

    Returns
    -------
    pd.Series
        Transformed values.

    Raises
    ------
    ValueError
        If transform type is invalid or transformation fails.

    Notes
    -----
    For log10 transform, all values must be positive. Zero or negative
    values will raise an error.
    """
    if transform == 'none':
        return values

    elif transform == 'log10':
        if (values <= 0).any():
            n_invalid = (values <= 0).sum()
            raise ValueError(
                f"Cannot apply log10 transform: {n_invalid} values are <= 0. "
                f"Log transform requires all positive values."
            )
        return pd.Series(np.log10(values), index=values.index)

    else:
        raise ValueError(
            f"Invalid transform '{transform}'. Valid options: 'none', 'log10'"
        )


def inverse_transform(values: pd.Series, transform: str) -> pd.Series:
    """
    Apply inverse transformation to recover original scale.

    Parameters
    ----------
    values : pd.Series
        Transformed values.
    transform : str
        Type of transform: 'none' or 'log10'.

    Returns
    -------
    pd.Series
        Values in original scale.
    """
    if transform == 'none':
        return values

    elif transform == 'log10':
        return pd.Series(10 ** values, index=values.index)

    else:
        raise ValueError(
            f"Invalid transform '{transform}'. Valid options: 'none', 'log10'"
        )


def export_summary_table(
    df: pd.DataFrame,
    output_path: str,
    parameter_name: str
) -> None:
    """
    Export a summary table of assay data.

    Parameters
    ----------
    df : pd.DataFrame
        Assay data for a single parameter.
    output_path : str
        Path to output CSV file.
    parameter_name : str
        Name of the parameter (for filename).
    """
    summary = {
        'Parameter': parameter_name,
        'N': len(df),
        'Mean': df['value'].mean(),
        'SD': df['value'].std(),
        'Min': df['value'].min(),
        'Q1': df['value'].quantile(0.25),
        'Median': df['value'].median(),
        'Q3': df['value'].quantile(0.75),
        'Max': df['value'].max(),
        'Start_Date': df['date'].min(),
        'End_Date': df['date'].max()
    }

    summary_df = pd.DataFrame([summary])
    summary_df.to_csv(output_path, index=False)
    print(f"Summary table exported to: {output_path}")
