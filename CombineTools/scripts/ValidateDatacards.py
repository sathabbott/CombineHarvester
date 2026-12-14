#!/usr/bin/env python3

import CombineHarvester.CombineTools.ch as ch
import ROOT as R
import argparse
import json

R.PyConfig.IgnoreCommandLineOptions = True
R.gROOT.SetBatch(R.kTRUE)

R.TH1.AddDirectory(False)

parser = argparse.ArgumentParser()

parser.add_argument('cards',
                    help='Specifies the full path to the datacards to check')
parser.add_argument('--printLevel', '-p', default=1, type=int,
                    help='Specify the level of info printing (0-3, default:1)')
parser.add_argument('--readOnly', action='store_true',
                    help='If this is enabled, skip validation and only read the output json')
parser.add_argument('--checkUncertOver', '-c', default=0.1, type=float,
                    help='Report uncertainties which have a normalisation effect larger than this fraction (default:0.1)')
parser.add_argument('--reportSigUnder', '-s', default=0.001, type=float,
                    help='Report signals contributing less than this fraction of the total in a channel (default:0.001)')
parser.add_argument('--jsonFile', default='validation.json',
                    help='Path to the json file to read/write results from (default:validation.json)')
parser.add_argument('--mass', default='*',
                    help='Signal mass to use (default:*)')

args = parser.parse_args()


def print_uncertainty(data, key, message):
    if key not in data:
        print(">>>There were no warnings of type ", message)
        return
    counts = {name: sum(map(len, bins.values())) for name, bins in data[key].items()}
    print(">>>There were ", sum(counts.values()), "warnings of type ", message)
    if args.printLevel > 1:
        for name, count in counts.items():
            print("    For uncertainty", name, "there were ", count, " such warnings")
            if args.printLevel > 2:
                for channel, processes in data[key][name].items():
                    print("        In bin ", channel, "the affected processes are: ", json.dumps(list(processes)))


def print_bins(data, key, message, *, info=False, affected="processes"):
    kind = "alerts" if info else "warnings"
    if key not in data:
        print(">>>There were no", kind, "of type", message)
        return
    bins = data[key]
    total = sum(map(len, bins.values()))
    if info:
        print(">>>INFO: there were ", total, " alerts of type ", message)
    else:
        print(">>>There were ", total, "warnings of type ", message)
    if args.printLevel > 1:
        for channel, items in bins.items():
            print("    For bin", channel, "there were ", len(items),
                  f" such {kind}. The affected {affected} are: ", json.dumps(items))


cb = ch.CombineHarvester()
cb.SetFlag("check-negative-bins-on-import",0)
cb.SetFlag('workspaces-use-clone', True)

if not args.readOnly:
    cb.ParseDatacard(args.cards,"","",mass=args.mass)

    ch.ValidateCards(cb,args.jsonFile,args.checkUncertOver,args.reportSigUnder)

if args.printLevel > 0:
    print("================================")
    print("=======Validation results=======")
    print("================================")
    with open (args.jsonFile) as f:
        data = json.load(f)
        if not data:
            print(">>>There were no warnings")
        else :
            print_uncertainty(data,"uncertVarySameDirect","'up/down templates vary the yield in the same direction'")
            print_uncertainty(data,"uncertTemplSame","'up/down templates are identical'")
            print_uncertainty(data,"emptySystematicShape","'At least one of the up/down systematic uncertainty templates is empty'")
            print_uncertainty(data,"largeNormEff","'Uncertainty has normalisation effect of more than %.1f%%'"% (args.checkUncertOver*100))
            print_uncertainty(data,"smallShapeEff","'Uncertainty probably has no genuine shape effect'")
            print_bins(data,"emptyProcessShape","'Empty process'")
            print_bins(data,"emptyBkgBin","'Bins of the template empty in background'", affected="bins of the template")
            print_bins(data,"smallSignalProc","'Small signal process'", info=True)
