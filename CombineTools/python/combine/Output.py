#!/usr/bin/env python

from __future__ import absolute_import
from __future__ import print_function
import ROOT
import json
import os
import pprint
from collections import defaultdict
from array import array

import CombineHarvester.CombineTools.combine.utils as utils
import CombineHarvester.CombineTools.plotting as plot

from CombineHarvester.CombineTools.combine.CombineToolBase import CombineToolBase
import six
from HiggsAnalysis.CombinedLimit.tool_base import Output as _combine

isfloat = _combine.isfloat


class PrintFit(CombineToolBase):
    description = 'Print the output of MultimDitFit'
    requires_root = True

    def attach_args(self, group):
        CombineToolBase.attach_args(self, group)
        group.add_argument('input', help='The input file')
        group.add_argument(
            '--algo', help='The algo used in MultiDimFit', default='none')
        group.add_argument(
            '-P', '--POIs', help='The params that were scanned (in scan order)')
        group.add_argument(
            '--json', help='Write json output (format file.json:key1:key2..')

    run_method = _combine.PrintFit.run_method


class CollectLimits(CombineToolBase):
    description = 'Aggregate limit output from combine'
    requires_root = True
    default_name='limits.json'

    def attach_args(self, group):
        CombineToolBase.attach_args(self, group)
        group.add_argument(
            'input', nargs='+', default=[], help='The input files')
        group.add_argument(
            '-o', '--output', nargs='?', const='limits.json',
            default='limits.json', help="""The name of the output json file.
            When the --use-dirs option is set the enclosing directory name
            will be appended to the filename given here.""")
        group.add_argument(
            '--use-dirs', action='store_true',
            help="""Use the directory structure to create multiple limit
                 outputs and to set the output file names""")
        group.add_argument(
            '--toys', action='store_true',
            help="""Collect toy values""")
        group.add_argument(
            '--limit-err', action='store_true',
            help="""Also store the uncertainties on the limit""")

    run_method = _combine.CollectLimits.run_method


class CollectGoodnessOfFit(CombineToolBase):
    description = 'Aggregate Goodness of Fit output from fit and toys'
    requires_root = True
    default_name = 'gof.json'

    def attach_args(self, group):
        CombineToolBase.attach_args(self, group)
        group.add_argument('--input', nargs='+', default=[], help='The input files')
        group.add_argument(
            '-o', '--output', nargs='?', const='gof.json',
            default='gof.json', help="""The name of the output json file.
            When the --use-dirs option is set the enclosing directory name
            will be appended to the filename given here.""")
        group.add_argument(
            '--use-dirs', action='store_true',
            help="""Use the directory structure to create multiple limit
                 outputs and to set the output file names""")

    run_method = _combine.CollectGoodnessOfFit.run_method
