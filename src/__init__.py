"""
Pharmaceutical Control Chart Application

A production-ready Python application for statistical process control
in pharmaceutical analytical laboratories.

Modules:
- data_io: Data loading and validation
- charts: Control chart calculations (I-MR, Xbar-R, EWMA, CUSUM)
- rules: Western Electric and Nelson control rules
- plotting: Chart visualization and reporting

Author: Biostatistics & Data Science
Version: 1.0.0
"""

__version__ = '1.0.0'
__author__ = 'Biostatistics & Data Science'

from . import data_io
from . import charts
from . import rules
from . import plotting

__all__ = ['data_io', 'charts', 'rules', 'plotting']
