"""Check the rate covariance against direct selections at the same fit draws."""

from ctypes import c_float
from math import sqrt

import ROOT
import CombineHarvester.CombineTools.ch as ch


def test_rate_covariance():
    cb = ch.CombineHarvester()
    cb.CreateParameterIfEmpty("scale")
    param = cb.GetParameter("scale")
    param.set_val(0.25)
    labels = [("a", "sig"), ("a", "bkg"), ("b", "sig"), ("b", "sig")]
    selections = []
    for i, (channel, process) in enumerate(labels):
        proc, syst = ch.Process(), ch.Systematic()
        for obj in (proc, syst):
            obj.set_bin(channel)
            obj.set_process(process)
            obj.set_mass(str(i))
        proc.set_rate(2.2 + i)
        syst.set_name("scale")
        syst.set_type("lnN")
        syst.set_value_u(1.03 + i * 0.01)
        cb.InsertProcess(proc)
        cb.InsertSystematic(syst)
    for channel, process in labels:
        selected = cb.cp()
        selected.bin([channel]).process([process])
        selections.append(selected)

    var = ROOT.RooRealVar("scale", "", 0.25, -5, 5)
    fit = ROOT.RooFitResult("fit", "")
    fit.setFinalParList(ROOT.RooArgList(var))
    matrix = ROOT.TMatrixDSym(1)
    matrix[0][0] = 0.04
    fit.setCovarianceMatrix(matrix)
    rng = ROOT.RooRandom.randomGenerator()
    rng.SetSeed(351)
    n, draws = len(labels), 12
    result = cb.GetRateCovariance(fit, draws)
    result.SetDirectory(0)
    assert result.GetEntries() == n * n * (draws + 1)
    after = rng.Rndm()
    assert param.val() == 0.25
    assert result.GetBinContent(1, n) > 0

    rng.SetSeed(351)
    fit.randomizePars()  # The initial draw creates the parameter list.
    nominal = [c_float(sel.GetRate()).value for sel in selections]
    assert nominal[2] == nominal[3] > 9
    sums = [[0.0] * n for _ in labels]
    for _ in range(draws):
        param.set_val(fit.randomizePars().first().getVal())
        delta = [sel.GetRate() - value for sel, value in zip(selections, nominal)]
        for i, a in enumerate(delta):
            for j, b in enumerate(delta):
                sums[i][j] = c_float(sums[i][j] + a * b).value
    assert rng.Rndm() == after
    param.set_val(0.25)
    rng.SetSeed(351)
    correlation = cb.GetRateCorrelation(fit, draws)
    assert param.val() == 0.25 and rng.Rndm() == after
    assert correlation.GetEntries() == n * n * (draws + 2)
    sigma = [sqrt(result.GetBinContent(i + 1, n - i)) for i in range(n)]
    for i, label in enumerate(labels):
        assert result.GetXaxis().GetBinLabel(i + 1) == ",".join(label)
        assert result.GetYaxis().GetBinLabel(n - i) == ",".join(label)
        for j in range(n):
            assert result.GetBinContent(j + 1, n - i) == c_float(sums[i][j] / draws).value
            expected = result.GetBinContent(j + 1, n - i) / (sigma[i] * sigma[j])
            assert correlation.GetBinContent(j + 1, n - i) == c_float(expected).value


if __name__ == "__main__":
    test_rate_covariance()
