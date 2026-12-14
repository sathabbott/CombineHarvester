#!/usr/bin/env python

from __future__ import absolute_import
from __future__ import print_function
import ROOT

import CombineHarvester.CombineTools.combine.utils as utils
from CombineHarvester.CombineTools.combine.opts import OPTS

from CombineHarvester.CombineTools.combine.CombineToolBase import CombineToolBase
from HiggsAnalysis.CombinedLimit.tool_base import Workspace as _combine


class PrintWorkspace(CombineToolBase):
    description = 'Load a Workspace and call Print()'
    requires_root = True

    def attach_args(self, group):
        CombineToolBase.attach_args(self, group)
        group.add_argument(
            'input', help='The input specified as FILE:WORKSPACE')

    run_method = _combine.PrintWorkspace.run_method


class ModifyDataSet(CombineToolBase):
    description = 'Change the name of a dataset in an existing workspace'
    requires_root = True

    def attach_args(self, group):
        CombineToolBase.attach_args(self, group)
        group.add_argument(
            'input', help='The input specified as FILE:WORKSPACE:DATASET or FILE:WORKSPACE')
        group.add_argument(
            'output', help='The output specified as FILE:WORKSPACE:DATASET or FILE:WORKSPACE')
        group.add_argument(
            '-d', '--data', help='Source data from other file, either FILE:WORKSPACE:DATA or FILE:DATA')

    run_method = _combine.ModifyDataSet.run_method
