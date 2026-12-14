#!/usr/bin/env python

from __future__ import absolute_import
from __future__ import print_function
import os
import six.moves.cPickle as pickle
import math
import json
import itertools
import hashlib
import ROOT
from array import array
import numpy as np
from pprint import pprint
from functools import partial
from CombineHarvester.CombineTools.combine.opts import OPTS
from CombineHarvester.CombineTools.combine.CombineToolBase import CombineToolBase
import six
from six.moves import range
from six.moves import zip
from HiggsAnalysis.CombinedLimit.tool_base import TaylorExpand as _combine

# Keep CombineHarvester job submission through self.flush_queue().
Eval = _combine.Eval
Permutations = _combine.Permutations
GenerateStencils = _combine.GenerateStencils
GenerateDebugGraph = _combine.GenerateDebugGraph
ExpansionTerm = _combine.ExpansionTerm


class TaylorExpand(CombineToolBase):
    description = 'Calculate nuisance parameter impacts'
    requires_root = True

    def __init__(self):
        CombineToolBase.__init__(self)
        self.nll = None

    def attach_intercept_args(self, group):
        CombineToolBase.attach_intercept_args(self, group)
        group.add_argument('--name', '-n', default='Test')
        group.add_argument('-m', '--mass', required=True)
        group.add_argument('-d', '--datacard', required=True)

    get_results = _combine.TaylorExpand.get_results

    def attach_args(self, group):
        CombineToolBase.attach_args(self, group)
        group.add_argument('--config',
                           help=('json configuration file'))
        group.add_argument('--order', type=int, default=2,
                           help=('Taylor expand up to and including this order'))
        group.add_argument('--cross-order', type=int, default=2,
                           help=('Taylor expand up to and including this order for the cross-order terms'))
        group.add_argument('--choose-POIs', default=None,
                           help=('Explict list POIs to expand in'))
        group.add_argument('--do-fits', action='store_true',
                           help=('Actually do the fits'))
        group.add_argument('--test-mode', type=int, default=0,
                           help=('Test on the workspace'))
        group.add_argument('--test-args', type=str, default='',
                           help=('List of comma separated args to be interpreted by the test-mode'))
        group.add_argument('--save', default=None,
                           help=('Save results to a json file'))
        group.add_argument('--load', default=None,
                           help=('Load results from a json file'))
        group.add_argument('--stencil-add', type=int, default=0,
                           help=('Add additional points to each stencil'))
        group.add_argument('--stencil-min', type=int, default=3,
                           help=('Minimum number of points in stencil'))
        group.add_argument('--drop-threshold', type=float, default=0.,
                           help=('Drop contributions below this threshold'))
        group.add_argument('--multiple', type=int, default=1,
                           help=('Run multiple fixed points in one combine job'))
        group.add_argument('--workspace-bestfit', action='store_true',
                           help=('Update the best-fit using the workspace snapshot'))
        group.add_argument('--linear-workaround', default=None,
                           help=('Comma separated list of POIs that require special treatment due to a linear NLL'))

    load_workspace = _combine.TaylorExpand.load_workspace
    get_snpashot_pois = _combine.TaylorExpand.get_snpashot_pois
    fix_TH2 = _combine.TaylorExpand.fix_TH2
    run_method = _combine.TaylorExpand.run_method
