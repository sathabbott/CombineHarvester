from __future__ import absolute_import
from __future__ import print_function
import ROOT
import re

from HiggsAnalysis.CombinedLimit.tool_base.utils import (
    get_fixed_results, get_none_results, get_robusthesse, get_roofitresult,
    get_singles_results, prefit_from_workspace, split_vals,
)


def list_from_workspace(file, workspace, set):
    """Create a list of strings from a RooWorkspace set"""
    res = []
    wsFile = ROOT.TFile(file)
    ws = wsFile.Get(workspace)
    argSet = ws.set(set)
    it = argSet.createIterator()
    var = it.Next()
    while var:
        res.append(var.GetName())
        var = it.Next()
    return res
