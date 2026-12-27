"""Shim: maps highspy.Highs onto the HiGHS object bundled with SciPy, which has the API the certifier uses.
HiGHS only proposes dual rays; every closed leaf is accepted by the certifier's exact integer test."""
from scipy.optimize._highspy import _core
HighsModelStatus=_core.HighsModelStatus
Highs=_core._Highs
