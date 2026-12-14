from __future__ import absolute_import
from __future__ import print_function
import ROOT
import json
import itertools
import glob
import sys
import re
import zipfile
import os
import bisect
from math import floor
from array import array

import CombineHarvester.CombineTools.combine.utils as utils
from CombineHarvester.CombineTools.combine.CombineToolBase import CombineToolBase
import CombineHarvester.CombineTools.plotting as plot
import six
from six.moves import range
from HiggsAnalysis.CombinedLimit.tool_base import LimitGrids as _combine

# Keep CombineHarvester job submission through self.flush_queue().


class AsymptoticGrid(CombineToolBase):
    description = 'Calculate asymptotic limits on parameter grids'
    requires_root = True

    def attach_intercept_args(self, group):
        CombineToolBase.attach_intercept_args(self, group)
        group.add_argument('--setParameters', default=None)
        group.add_argument('--freezeParameters', default=None)

    def attach_args(self, group):
        CombineToolBase.attach_args(self, group)
        group.add_argument('config', help='json config file')

    run_method = _combine.AsymptoticGrid.run_method


class HybridNewGrid(CombineToolBase):
    description = 'Calculate toy-based limits on parameter grids'
    requires_root = True

    def attach_intercept_args(self, group):
        CombineToolBase.attach_intercept_args(self, group)
        group.add_argument('--setParameters', default=None)
        group.add_argument('--freezeParameters', default=None)

    def attach_args(self, group):
        CombineToolBase.attach_args(self, group)
        group.add_argument('config', help='json config file')
        group.add_argument('--cycles', default=0, type=int, help='Number of job cycles to create per point')
        group.add_argument('--output', action='store_true', help='Write CLs grids into an output file')
        group.add_argument('--from-asymptotic', default=None, help='JSON file which will be used to create a limit grid automatically')

    GetCombinedHypoTest = _combine.HybridNewGrid.GetCombinedHypoTest
    ValidateHypoTest = _combine.HybridNewGrid.ValidateHypoTest
    run_method = _combine.HybridNewGrid.run_method

    def PlotTestStat(self, result, name, opts, poi_vals, point_info=None):
        sign = -1.
        if opts['one_sided']:
            sign = 1.
        null_vals = [x * sign * 2. for x in result.GetNullDistribution().GetSamplingDistribution()]
        alt_vals = [x * sign * 2. for x in result.GetAltDistribution().GetSamplingDistribution()]
        if len(null_vals) == 0 or len(alt_vals) == 0:
            print('>> Errror in PlotTestStat for %s, null and/or alt distributions are empty')
            return
        plot.ModTDRStyle()
        canv = ROOT.TCanvas(name, name)
        pad = plot.OnePad()[0]
        min_val = min(min(alt_vals), min(null_vals))
        max_val = max(max(alt_vals), max(null_vals))
        min_plot_range = min_val - 0.05 * (max_val - min_val)
        if opts['one_sided']:
            min_plot_range = 0.
            pad.SetLogy(True)
        max_plot_range = max_val + 0.05 * (max_val - min_val)
        hist_null = ROOT.TH1F('null', 'null', 40, min_plot_range, max_plot_range)
        hist_alt = ROOT.TH1F('alt', 'alt', 40, min_plot_range, max_plot_range)
        for val in null_vals: hist_null.Fill(val)
        for val in alt_vals: hist_alt.Fill(val)
        hist_alt.SetLineColor(ROOT.TColor.GetColor(4, 4, 255))
        hist_alt.SetFillColor(plot.CreateTransparentColor(ROOT.TColor.GetColor(4, 4, 255), 0.4))
        hist_alt.GetXaxis().SetTitle('-2 #times ln(^{}L_{%s}/^{}L_{%s})' % (opts['alt_label'], opts['null_label']))
        hist_alt.GetYaxis().SetTitle('Pseudo-experiments')
        hist_alt.Draw()
        hist_null.SetLineColor(ROOT.TColor.GetColor(252, 86, 11))
        hist_null.SetFillColor(plot.CreateTransparentColor(ROOT.TColor.GetColor(254, 195, 40), 0.4))
        hist_null.Draw('SAME')
        val_obs = result.GetTestStatisticData() * sign * 2.
        obs = ROOT.TArrow(val_obs, 0, val_obs, hist_alt.GetMaximum() * 0.3, 0.05, '<-|')
        obs.SetLineColor(ROOT.kRed)
        obs.SetLineWidth(3)
        obs.Draw()
        # exp_line = ROOT.TLine()
        # plot.Set(exp_line, LineStyle=2, LineColor=ROOT.kRed, LineWidth=1)
        # if point_info is not None:
        #     for exp in ['exp-2', 'exp-1', 'exp0', 'exp+1', 'exp+2']:
        #         if exp in point_info:
        #             exp_line.DrawLine(2*sign*point_info[exp][3], 0, 2*sign*point_info[exp][3], hist_alt.GetMaximum() * 0.3)
        plot.FixTopRange(pad, plot.GetPadYMax(pad), 0.25)
        leg = plot.PositionedLegend(0.22, 0.2, 3, 0.02)
        leg.AddEntry(hist_alt, opts['alt_label'], 'F')
        leg.AddEntry(hist_null, opts['null_label'], 'F')
        leg.AddEntry(obs, 'Observed', 'L')
        leg.Draw()
        plot.DrawCMSLogo(pad, 'CMS', opts['cms_subtitle'], 0, 0.15, 0.035, 1.2)
        pt_l = ROOT.TPaveText(0.23, 0.75, 0.33, 0.9, 'NDCNB')
        pt_l.AddText('Model:')
        pt_l.AddText('Toys:')
        pt_l.AddText('CLs+b:')
        pt_l.AddText('CLb:')
        pt_l.AddText('CLs:')
        # if point_info is not None:
        #     for exp in ['exp-2', 'exp-1', 'exp0', 'exp+1', 'exp+2']:
        #         pt_l.AddText(exp)
        plot.Set(pt_l, TextAlign=11, TextFont=62, BorderSize=0)
        pt_l.Draw()
        pt_r = ROOT.TPaveText(0.33, 0.75, 0.63, 0.9, 'NDCNB')
        pt_r.AddText('%s [%s = %.1f, %s = %.1f]' % (opts['model_label'], opts['poi_labels'][0], poi_vals[0], opts['poi_labels'][1], poi_vals[1]))
        pt_r.AddText('%i (%s) + %i (%s)' % (result.GetNullDistribution().GetSize(), opts['null_label'], result.GetAltDistribution().GetSize(), opts['alt_label']))
        pt_r.AddText('%.3f #pm %.3f' % (result.CLsplusb(), result.CLsplusbError()))
        pt_r.AddText('%.3f #pm %.3f' % (result.CLb(), result.CLbError()))
        pt_r.AddText('%.3f #pm %.3f' % (result.CLs(), result.CLsError()))
        # if point_info is not None:
        #     for exp in ['exp-2', 'exp-1', 'exp0', 'exp+1', 'exp+2']:
        #         pt_r.AddText('%.3f #pm %.3f' % (point_info[exp][0], point_info[exp][1]))
        plot.Set(pt_r, TextAlign=11, TextFont=42, BorderSize=0)
        pt_r.Draw()
        pad.GetFrame().Draw()
        pad.RedrawAxis()
        for fmt in opts['formats']:
            canv.SaveAs(fmt)
