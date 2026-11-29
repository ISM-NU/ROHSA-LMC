"""Known-answer test for the L-BFGS-B stop classification in score.py."""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from score import classify_stops  # noqa: E402

LOG = """noise
 lbfgsb_stop n=208 iter=769 evals=801 f=  3.1E+03 projg= 8.6E+01 task=STOP: TOTAL NO. of f AND g EVALUATIONS EXCEEDS LIMIT
 lbfgsb_stop n=784 iter=300 evals=310 f=  3.7E+03 projg= 2.1E-06 task=CONVERGENCE: NORM_OF_PROJECTED_GRADIENT_<=_PGTOL
 lbfgsb_stop n=3088 iter=90 evals=95 f=  6.0E+03 projg= 2.0E+00 task=STOP: CPU
 lbfgsb_stop n=3088 iter=90 evals=95 f=  6.0E+03 projg= 2.0E+00 task=CONVERGENCE: REL_REDUCTION_OF_F_<=_FACTR*EPSMCH
"""


def test_classify_stops():
    tasks, classes = classify_stops(LOG)
    assert tasks[0] == "STOP: TOTAL NO. of f AND g EVALUATIONS EXCEEDS LIMIT"
    assert classes == ["limit", "converged", "other", "converged"]


def test_no_stop_lines():
    assert classify_stops("nothing") == ([], [])
