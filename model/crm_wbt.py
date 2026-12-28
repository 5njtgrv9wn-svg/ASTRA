"""CRM wing, body and horizontal tail at 0 degrees; see crm.py."""
from . import crm


def build():
    return crm.build("crm_wbt")


def bspline_text():
    return crm.bspline_text(build())
