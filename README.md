# CombineHarvester

Full documentation: http://cms-analysis.github.io/CombineHarvester

## Performance branch

This branch starts from v3.0.0-pre1 and works with Combine v10.1.0.
The quick start builds the two performance branches together in a
fresh CMSSW_14_1_0_pre4 area.

`ValidateDatacards.py` reuses the normalized nominal histogram for
shape variations of the same process in the same channel. Each call
recomputes the shapes, so validating after a fit uses the new parameter
values. The text and JSON reports use the same checks.

`GetRate`, `GetShape`, `VariableRebin` and `ZeroBins` look up processes
by bin and process name before checking the remaining properties with
`MatchingProcess`. The lookup lasts for one call. You can still edit or
filter the model between calls. Small selections use a direct scan.

`GetRateCovariance` evaluates each bin and process selection once
per draw from the fit and updates the matrix one row at a time.
`GetRateCorrelation` saves the standard deviations before scaling
that matrix in place. Both keep the bin labels and entry counts.
`GetUncertainty`, `GetShapeWithUncertainty` and `GetRateCovariance`
share the sampling loop and restore the original parameters.
Run `python3 CombineTools/test/test_rate_covariance.py` after
`cmsenv` to compare the matrix against direct rate calculations
with the same random seed.

String filters such as `bin` and `process` compile each regular
expression once per call. For long lists of exact names they can
build a temporary lookup table. The selected objects keep their
original order.

With the matching Combine branch, `GetShape` and
`GetShapeWithUncertainty` read cached bin values for eligible
`autoMCStats` processes. They leave the observable at the last bin
center. Other shapes and builds with Combine v10.1.0 use the full
RooFit scan.

When the workspace was built with `--no-wrappers`,
`ParseCombineWorkspace` can recreate the process wrappers in memory
if `CMSHistErrorPropagator` still holds the individual histograms.
This does not recover individual processes from `--use-histsum`.

`WriteDatacard` groups signal masses and histogram or counting bins
in one pass. Shape lookup uses the same index for reading and writing.
An exact process and bin match comes first, followed by a bin match,
a process match and the global wildcard. The first declaration wins
when two entries use the same pair.

For Python, use Combine v10.1.0 or the
[matching performance branch](https://github.com/sathabbott/HiggsAnalysis-CombinedLimit/tree/codex/combine-performance).
Keep the existing `CombineHarvester.CombineTools` imports. Matching plotting,
workspace, limit and scan helpers come from Combine. CombineHarvester keeps
its own axis formatting, graph adjustments, command-line arguments and job
submission methods.

## Quick start

This package requires HiggsAnalysis/CombinedLimit to be in your local CMSSW area. We follow the release recommendations of the combine developers which can be found [here](https://cms-analysis.github.io/HiggsAnalysis-CombinedLimit/#setting-up-the-environment-and-installation). The CombineHarvester framework is compatible with the CMSSW 14_1_X and 11_3_X series releases. The default branch, `main`, is for developments in the 14_1_X releases, and the current recommended tag is `v3.0.0-pre1`. The `v2.1.0` tag should be used in CMSSW_11_3_X.

A new full release area can be set up and compiled in the following steps:

    cmsrel CMSSW_14_1_0_pre4
    cd CMSSW_14_1_0_pre4/src
    cmsenv
    git clone -b codex/combine-performance https://github.com/sathabbott/HiggsAnalysis-CombinedLimit.git HiggsAnalysis/CombinedLimit
    git clone -b codex/combine-performance https://github.com/sathabbott/CombineHarvester.git CombineHarvester
    scram b

Previously this package contained some analysis-specific subpackages. These packages can now be found [here](https://gitlab.cern.ch/cms-hcg/ch-areas). If you would like a repository for your analysis package to be created in that group, please create an issue in the CombineHarvester repository stating the desired package name and your NICE username. Note: you are not obliged to store your analysis package in this central group.
