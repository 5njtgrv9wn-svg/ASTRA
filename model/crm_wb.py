"""CRM wing and body without tail; see crm.py."""
from . import crm


def build():
    return crm.build("crm_wb")


def bspline_text():
    return crm.bspline_text(build())
