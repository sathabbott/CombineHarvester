"""Use the companion Combine plotters and keep the local axes and graph helpers.

Keep transparent colors alive here. Code using both plotting modules can
clear one module's color list without releasing the other's references.
"""
from __future__ import absolute_import
from __future__ import print_function
import ROOT as R
import math
from array import array
import re
import json
import types
import six
import ctypes
from six.moves import range

from HiggsAnalysis.CombinedLimit.util.plotting import (
    ApplyGraphYOffset, CreateAxisHist, CreateAxisHists, DrawCMSLogo, DrawHorizontalLine,
    DrawLimitBand, DrawTitle, DrawVerticalBand, DrawVerticalLine, FilterGraph,
    FindCrossingsWithSpline, FixBothRanges, FixBoxPadding, FixOverlay, FixTopRange, Get,
    GetAxisHist, GetPadYMax, GetPadYMaxInRange, GetPadYMin, GraphDifference, GraphDivide,
    ImproveMinimum, LimitBandTGraphFromJSON, LimitTGraphFromJSON, LimitTGraphFromJSONFile,
    MakeErrorBand, MakeRatioHist, MakeTChain, ModTDRStyle, MultiRatioSplit,
    MultiRatioSplitColumns, NewInterpolate, OnePad, ParamFromFilename, PositionedLegend,
    RemoveGraphXDuplicates, RemoveGraphYAbove, RemoveGraphYAll, RemoveInXRange, RemoveNearMin,
    RemoveSmallDelta, RocCurveFrom1DHists, Set, SetBirdPalette, SetCorrMatrixPalette,
    SetDeepSeaPalette, SetTDRStyle, SetupTwoPadSplitAsRatio, SortGraph,
    StandardLimitsFromJSONFile, StyleLimitBand, TFileIsGood, TGraph2DFromTree, TGraphFromTree,
    TH2FromTGraph2D, ThreePadSplit, ToyTGraphFromJSON, ToyTGraphFromJSONFile, TwoPadSplit,
    TwoPadSplitColumns, bestFit, contourFromTH2, fastFillTH2, fillInvertedTH2, fillTH2,
    frameTH2D, getOverlayMarkerAndLegend, higgsConstraint, isclose, makeHist1D, makeHist2D,
    makeVarBinHist2D, rebin, treeToHist2D,
)

COL_STORE = []


def CreateTransparentColor(color, alpha):
    adapt = R.gROOT.GetColor(color)
    new_idx = R.gROOT.GetListOfColors().GetLast() + 1
    trans = R.TColor(
        new_idx, adapt.GetRed(), adapt.GetGreen(), adapt.GetBlue(), '', alpha)
    COL_STORE.append(trans)
    trans.SetName('userColor%i' % new_idx)
    return new_idx


def SetMinToZero(graph):
    min = 999.
    minNum = -1
    for i in range(graph.GetN()):
        if graph.GetY()[i] < min :
            min = graph.GetY()[i]
            minNum = i
    for i in range(graph.GetN()):
        graph.SetPoint(i, graph.GetX()[i], graph.GetY()[i]-min)


def ReZeroTGraph(gr, doIt=False):
    fit_x = 0.
    fit_y = 0.
    for i in range(gr.GetN()):
        if gr.GetY()[i] == 0.:
            fit_x = gr.GetX()[i]
            fit_y = gr.GetY()[i]
            break
    min_x = 0.
    min_y = 0.
    for i in range(gr.GetN()):
        if gr.GetY()[i] < min_y:
            min_y = gr.GetY()[i]
            min_x = gr.GetX()[i]
    if min_y < fit_y:
        print('[ReZeroTGraph] Fit minimum was (%f, %f)' % (fit_x, fit_y))
        print('[ReZeroTGraph] Better minimum was (%f, %f)' % (min_x, min_y))
        if doIt:
            for i in range(gr.GetN()):
                before = gr.GetY()[i]
                gr.GetY()[i] -= min_y
                after = gr.GetY()[i]
                # print 'Point %i, before=%f, after=%f' % (i, before, after)
    return min_y


def StandardAxes(xaxis, yaxis, var, units):
    width = xaxis.GetBinWidth(1)
    w_label = "%.1f" % width
    if units == "":
        xaxis.SetTitle(var)
        yaxis.SetTitle("Events / " + w_label)
    else:
        xaxis.SetTitle(var + " (" + units + ")")
        yaxis.SetTitle("Events / " + w_label + " " + units)
