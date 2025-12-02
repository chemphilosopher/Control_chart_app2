# Pharmaceutical Control Chart Application

A state-of-the-art, production-ready Python application for statistical process control (SPC) in pharmaceutical analytical laboratories. Implements control charts conforming to ICH Q2(R2), ICH Q14, and USP <1032>/<1033>/<1034> guidance.

## Features

### Chart Types
- **I-MR (Individual and Moving Range)**: For individual measurements (most common in analytical labs)
- **Xbar-R (Average and Range)**: For subgrouped data
- **EWMA (Exponentially Weighted Moving Average)**: Sensitive to small shifts
- **CUSUM (Cumulative Sum)**: Detects sustained process drift

### Control Rules
Implements Western Electric (1956) and Nelson (1984) rules:
- **Rule 1**: Any point beyond ±3σ
- **Rule 2**: 2 out of 3 consecutive points in Zone A or beyond
- **Rule 3**: 4 out of 5 consecutive points in Zone B or beyond
- **Rule 4**: 9 consecutive points on same side of center
- **Rule 5**: 6 consecutive points trending
- **Rule 6**: 15 consecutive points in Zone C
- **Rule 7**: 14 consecutive points alternating
- **Rule 8**: 8 consecutive points outside Zone C

### Data Handling
- CSV input with comprehensive validation
- Support for metadata (analyst, instrument, batch, reagent lot)
- Data transformations (log10 for log-normal distributions)
- Baseline selection for control limit calculation
- Automatic handling of invalid data points

### Output
- High-quality PNG charts (300 DPI, publication-ready)
- Text/Markdown summary reports
- Clear violation flagging and interpretation
- Specification limit overlays

## Installation

### Requirements
- Python 3.8 or higher
- Standard scientific Python libraries (see `requirements.txt`)

### Setup
```bash
# Clone or download the repository
cd Control_chart_app2

# Install dependencies
pip install -r requirements.txt

# Verify installation
python main.py --help
```

## Quick Start

### 1. Run with Example Data

Generate an I-MR chart for potency:
```bash
python main.py \
  --data examples/assay_data_example.csv \
  --config config/control_chart_config.yml \
  --parameter potency
```

Output files will be created in `output/` directory:
- `potency_I-MR_all_all.png` - Control chart
- `potency_I-MR_all_all_report.txt` - Summary report

### 2. Process All Parameters

```bash
python main.py \
  --data examples/assay_data_example.csv \
  --config config/control_chart_config.yml \
  --all-parameters
```

### 3. Specify Date Range

```bash
python main.py \
  --data examples/assay_data_example.csv \
  --config config/control_chart_config.yml \
  --parameter slope \
  --start-date 2025-01-01 \
  --end-date 2025-02-28 \
  --output-dir output/january_february
```

## Data Format

### CSV Input File

Your CSV file must contain these columns:
- `date` (YYYY-MM-DD format)
- `parameter_name` (e.g., "potency", "slope", "EC50")
- `value` (numeric)

Optional but recommended columns:
- `batch_id` - Batch/lot identifier
- `analyst` - Analyst name
- `instrument` - Instrument ID
- `reagent_lot` - Reagent lot number
- `is_valid` - Boolean flag (True/False)

**Example:**
```csv
date,parameter_name,value,batch_id,analyst,instrument,reagent_lot,is_valid
2025-01-05,potency,98.5,LOT001,JSmith,HPLC-01,RGT-2024-12,True
2025-01-06,potency,99.2,LOT001,JSmith,HPLC-01,RGT-2024-12,True
2025-01-08,potency,98.8,LOT002,AMiller,HPLC-01,RGT-2024-12,True
```

See `examples/assay_data_example.csv` for a complete example.

## Configuration

### YAML Configuration File

Create a configuration file (e.g., `config/control_chart_config.yml`) specifying parameters and chart settings.

**Example:**
```yaml
parameters:
  - parameter_name: potency
    chart_type: I-MR
    transform: none
    baseline_start_date: 2025-01-05
    baseline_end_date: 2025-01-30
    min_baseline_points: 15

    rules:
      rule1_3sigma: true
      rule2_2of3_in_zone_a: true
      rule4_9_consecutive_same_side: true
      rule5_6_trending: true

    spec_lower: 95.0
    spec_upper: 105.0

  - parameter_name: EC50
    chart_type: CUSUM
    transform: log10  # Log transform for log-normal data
    baseline_start_date: 2025-01-05
    baseline_end_date: 2025-01-30
    min_baseline_points: 15

    cusum_k: 0.5
    cusum_h: 4.0
    cusum_type: two-sided
```

### Configuration Parameters

#### Common Parameters
- `parameter_name` (required): Name matching data CSV
- `chart_type` (required): `I-MR`, `XBAR-R`, `EWMA`, or `CUSUM`
- `transform`: `none` or `log10`
- `baseline_start_date`: Start of baseline period (YYYY-MM-DD)
- `baseline_end_date`: End of baseline period (YYYY-MM-DD)
- `min_baseline_points`: Minimum points required (typically 20-30)
- `spec_lower`, `spec_upper`: Specification limits (optional)

#### EWMA-Specific
- `ewma_lambda`: Smoothing parameter (0 < λ ≤ 1, typically 0.2)
- `ewma_L`: Control limit width (typically 3.0)

#### CUSUM-Specific
- `cusum_k`: Reference value in σ units (typically 0.5)
- `cusum_h`: Decision interval in σ units (typically 4-5)
- `cusum_type`: `one-sided` or `two-sided`

## Usage Examples

### Example 1: Basic I-MR Chart

```bash
python main.py \
  --data data/hplc_potency_2025.csv \
  --config config/potency_config.yml \
  --parameter potency
```

### Example 2: EWMA for Trend Detection

```bash
python main.py \
  --data data/slope_data.csv \
  --config config/slope_ewma.yml \
  --parameter slope \
  --start-date 2025-01-01 \
  --end-date 2025-06-30
```

### Example 3: CUSUM with Log Transform

```bash
python main.py \
  --data data/bioassay_ec50.csv \
  --config config/ec50_cusum.yml \
  --parameter EC50 \
  --output-dir output/ec50_monitoring
```

### Example 4: Batch Processing

```bash
python main.py \
  --data data/quarterly_data.csv \
  --config config/all_parameters.yml \
  --all-parameters \
  --start-date 2025-01-01 \
  --end-date 2025-03-31 \
  --output-dir output/Q1_2025
```

## Output Files

### Control Charts (PNG)
- High-resolution (300 DPI) for reports and presentations
- Clear violation markers (red points)
- Control limits and specification limits
- Statistics summary box
- Professional formatting for GMP documentation

### Summary Reports (TXT)
- Baseline statistics (mean, σ, control limits)
- Violation counts by rule
- Interpretation guidance
- Recommendations for follow-up

**Example Report:**
```
======================================================================
CONTROL CHART SUMMARY REPORT
======================================================================

Parameter: potency
Chart Type: I-MR
Transformation: none
Report Generated: 2025-02-24 14:30:00

----------------------------------------------------------------------
BASELINE STATISTICS
----------------------------------------------------------------------
Number of baseline points: 16
Center Line (CL): 98.925000
Process Std Dev (σ): 0.392641
Upper Control Limit (UCL): 100.102922
Lower Control Limit (LCL): 97.747078

----------------------------------------------------------------------
CONTROL RULE VIOLATIONS
----------------------------------------------------------------------
Total data points analyzed: 30
Points with violations: 8 (26.7%)

Violations by rule:
  - Rule 5: 6 points trending: 8 violation(s)

INTERPRETATION:
  The process shows evidence of special cause variation.
  Investigation is recommended to identify root causes.

======================================================================
RECOMMENDATIONS
======================================================================
1. Investigate special causes for out-of-control points
2. Review batch records, analyst notes, and instrument logs
3. Consider recalculating control limits if process has shifted
4. Document corrective actions in quality management system
```

## Module Documentation

### `src/data_io.py`
Functions for loading and validating assay data:
- `load_assay_data()`: Load CSV with validation
- `load_config()`: Load YAML configuration
- `filter_data_by_parameter()`: Extract specific parameter
- `apply_transform()`: Apply log10 or other transforms

### `src/charts.py`
Control chart calculations:
- `compute_imr_limits()`: I-MR control limits
- `compute_xbar_r_limits()`: Xbar-R control limits
- `compute_ewma()`: EWMA statistics and limits
- `compute_cusum()`: CUSUM statistics and limits
- `select_baseline()`: Baseline data selection

### `src/rules.py`
Western Electric and Nelson rules:
- `apply_control_rules()`: Apply configured rules
- `classify_zones()`: Zone classification (A, B, C)
- `summarize_violations()`: Violation summary
- Individual rule functions (`rule1_3sigma()`, etc.)

### `src/plotting.py`
Chart visualization:
- `plot_imr_chart()`: I-MR chart
- `plot_ewma_chart()`: EWMA chart
- `plot_cusum_chart()`: CUSUM chart
- `generate_summary_report()`: Text report

## Best Practices

### 1. Baseline Selection
- Use 20-30+ data points from an "in-control" period
- Baseline should represent stable process conditions
- Avoid including known special causes in baseline
- Review baseline data distribution before computing limits

### 2. Chart Selection
- **I-MR**: Default for individual analytical measurements
- **EWMA**: When detecting small shifts is critical (λ = 0.1-0.3)
- **CUSUM**: For sustained drift detection
- **Xbar-R**: When multiple measurements per batch are available

### 3. Transformations
- Use `log10` for log-normal data (EC50, IC50, some potency data)
- Check data distribution before selecting transform
- Interpret results on transformed scale

### 4. Control Rules
- Always enable Rule 1 (3σ limit)
- Add Rules 2-5 for enhanced sensitivity
- Be cautious with Rules 6-8 (may increase false alarms)

### 5. GMP Compliance
- Document all configuration files
- Archive raw data, config, and outputs together
- Include reports in batch records as appropriate
- Investigate all out-of-control conditions per SOP
- Periodically review and update control limits

## Troubleshooting

### Error: "Insufficient baseline data"
**Solution**: Reduce `min_baseline_points` or expand baseline date range.

### Error: "Cannot apply log10 transform: values are <= 0"
**Solution**: Check for zero or negative values. Log transform requires all positive values.

### Warning: "Found duplicate entries"
**Solution**: Review data for repeated measurements on same date/batch. May be valid (replicates) or data error.

### Charts show excessive violations
**Possible causes**:
- Baseline not representative (process was not in control)
- True process shift occurred
- Too many sensitive rules enabled
- Incorrect specification of control limits

**Actions**:
- Review baseline selection criteria
- Investigate process changes
- Adjust rules configuration
- Verify calculation parameters

## Advanced Usage

### Custom Control Limit Multipliers

Modify `charts.py` functions to use different sigma multipliers (e.g., ±2σ instead of ±3σ for tighter control).

### Integration with LIMS

Adapt `data_io.load_assay_data()` to parse your LIMS export format. The function is designed to be extensible.

### Batch Processing Script

Create a shell script to process multiple files:
```bash
#!/bin/bash
for file in data/*.csv; do
    python main.py --data "$file" --config config/config.yml --all-parameters
done
```

## References

### Statistical Methods
1. Montgomery, D.C. (2013). *Statistical Quality Control*, 7th Edition. Wiley.
2. AIAG (2005). *Statistical Process Control (SPC) Reference Manual*, 2nd Edition.
3. Wheeler, D.J. & Chambers, D.S. (1992). *Understanding Statistical Process Control*. SPC Press.
4. Nelson, L.S. (1984). "The Shewhart Control Chart—Tests for Special Causes." *Journal of Quality Technology*, 16(4), 237-239.

### Regulatory Guidance
- ICH Q2(R2): Validation of Analytical Procedures
- ICH Q14: Analytical Procedure Development
- USP <1032>: Design and Development of Biological Assays
- USP <1033>: Biological Assay Validation
- USP <1034>: Analysis of Biological Assays

## License

This application is provided for use in pharmaceutical quality control and analytical method monitoring. Modify and extend as needed for your organization's requirements.

## Support

For questions, issues, or feature requests, please consult with your organization's biostatistics or data science team.

---

**Version**: 1.0.0
**Last Updated**: 2025-02-24
**Author**: Biostatistics & Data Science Team
