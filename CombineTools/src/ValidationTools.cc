#include "CombineHarvester/CombineTools/interface/ValidationTools.h"
#include "CombineHarvester/CombineTools/interface/CombineHarvester.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <vector>

namespace ch {
void PrintSystematic(Systematic* sys) {
  std::cout << "Systematic " << sys->name() << " for process " << sys->process()
            << " in region " << sys->bin() << " :";
}

void PrintProc(Process* proc) {
  std::cout << "Process " << proc->process() << " in region " << proc->bin() << " :";
}

namespace {
double relativeDifference(double x, double y) {
  double sum = std::abs(x) + std::abs(y);
  return sum > 0 ? 2 * std::abs(x - y) / sum : 0;
}

void report(json* out, Systematic* sys, const char* key, const char* message,
            const char* down = " Down variation: ") {
  if (out) {
    (*out)[key][sys->name()][sys->bin()][sys->process()] =
        {{"value_u", sys->value_u()}, {"value_d", sys->value_d()}};
  } else {
    PrintSystematic(sys);
    std::cout << message << ": up variation: " << sys->value_u() << down << sys->value_d() << std::endl;
  }
}

void checkDirection(CombineHarvester& cb, json* out) {
  cb.ForEachSyst([&](Systematic* sys) {
    double u = sys->value_u(), d = sys->value_d();
    if (sys->type() == "shape" && ((u > 1 && d > 1) || (u < 1 && d < 1))) {
      report(out, sys, "uncertVarySameDirect", " Up/Down normalisations go in the same direction", ", down variation: ");
    }
  });
}

void checkTemplates(CombineHarvester& cb, json* out) {
  cb.ForEachSyst([&](Systematic* sys) {
    if (sys->type() != "shape" || !(std::abs(sys->value_u() - sys->value_d()) < 1e-7)) return;
    for (int i = 1; i <= sys->shape_u()->GetNbinsX(); ++i) {
      if (relativeDifference(sys->shape_u()->GetBinContent(i), sys->shape_d()->GetBinContent(i)) > 0.001) return;
    }
    report(out, sys, "uncertTemplSame", "Up/Down templates are identical", ", down variation: ");
  });
}

std::vector<Process*> emptyProcesses(CombineHarvester& cb) {
  std::vector<Process*> empty;
  cb.ForEachProc([&](Process* p) {
    if (p->rate() == 0) empty.push_back(p);
  });
  return empty;
}

bool hasEmptyProcess(const std::vector<Process*>& empty, Systematic* sys) {
  return std::any_of(empty.begin(), empty.end(), [&](Process* p) { return MatchingProcess(*sys, *p); });
}

template<class T>
void append(json& list, const T& item) {
  // The original NULL comparison selected integer zero. Null itself
  // becomes an array on push_back, including for a previously absent key.
  if (list != 0) list.push_back(item);
  else list = {item};
}

void checkEmptyShapes(CombineHarvester& cb, json* out) {
  auto empty = emptyProcesses(cb);
  for (auto p : empty) {
    if (out) append((*out)["emptyProcessShape"][p->bin()], p->process());
    else {
      PrintProc(p);
      std::cout << " has 0 yield" << std::endl;
    }
  }
  cb.ForEachSyst([&](Systematic* sys) {
    if (sys->type() == "shape" && (sys->value_u() == 0 || sys->value_d() == 0) && !hasEmptyProcess(empty, sys)) {
      report(out, sys, "emptySystematicShape", " At least one empty histogram");
    }
  });
}

void checkNorm(CombineHarvester& cb, double maxNormEff, json* out) {
  auto empty = emptyProcesses(cb);
  cb.ForEachSyst([&](Systematic* sys) {
    bool shape = sys->type() == "shape";
    if ((shape || sys->type() == "lnN") && !hasEmptyProcess(empty, sys) &&
        (std::abs(sys->value_u() - 1) > maxNormEff || (shape && std::abs(sys->value_d() - 1) > maxNormEff))) {
      report(out, sys, "largeNormEff", "Uncertainty has a large normalisation effect");
    }
  });
}

void checkEmptyBins(CombineHarvester& cb, json* out) {
  for (const auto& bin : cb.bin_set()) {
    auto hist = cb.cp().bin({bin}).backgrounds().GetShape();
    for (int i = 1; i <= hist.GetNbinsX(); ++i) {
      if (hist.GetBinContent(i) <= 0) {
        if (out) append((*out)["emptyBkgBin"][bin], i);
        else std::cout << "Channel " << bin << " bin " << i << " of the templates is empty in background" << std::endl;
      }
    }
  }
}

void checkSizeOfShapeEffect(CombineHarvester& cb, json* output) {
  // For histogram cards this selection depends only on (bin, process).
  // Keep GetShape's ordering, nuisance shifts and negative-bin treatment.
  // Build a fresh cache each call, since parameter values may have changed.
  bool reuse = !TH1::AddDirectoryStatus() && !cb.GetFlag("filters-use-regex");
  cb.ForEachProc([&](Process* p) {
    if (!p->shape() || p->pdf() || p->norm() || p->data()) reuse = false;
  });
  std::map<std::string, CombineHarvester> bins;
  std::map<std::pair<std::string, std::string>, TH1F> shapes;
  cb.ForEachSyst([&](Systematic* sys) {
    if (sys->type() != "shape") return;
    auto key = std::make_pair(sys->bin(), sys->process());
    auto [it, inserted] = shapes.try_emplace(key);
    auto& nominal = it->second;
    if (inserted) {
      auto bin = bins.find(key.first);
      if (bin == bins.end()) {
        bin = bins.emplace(key.first, cb.cp().bin({key.first})).first;
      }
      nominal = bin->second.cp().process({key.second}).GetShape();
      nominal.Scale(1. / nominal.Integral());
    }
    double up = 0, down = 0;
    for (int i = 1; i <= sys->shape_u()->GetNbinsX(); ++i) {
      double n = nominal.GetBinContent(i);
      up += relativeDifference(sys->shape_u()->GetBinContent(i), n);
      down += relativeDifference(sys->shape_d()->GetBinContent(i), n);
    }
    if (up < 0.001 && down < 0.001) {
      if (output) {
        (*output)["smallShapeEff"][sys->name()][sys->bin()][sys->process()] =
            {{"diff_u", up}, {"diff_d", down}};
      } else {
        PrintSystematic(sys);
        std::cout << "Uncertainty probably has no genuine shape effect. Summed relative difference per bin between normalised nominal and up shape: "
                  << up << " between normalised nominal and down shape: " << down << std::endl;
      }
    }
    if (!reuse) {
      shapes.clear();
      bins.clear();
    }
  });
}

void checkSignals(CombineHarvester& cb, double minSigFrac, json* out) {
  for (const auto& bin : cb.bin_set()) {
    auto signals = cb.cp().bin({bin}).signals();
    double total = signals.GetRate();
    for (const auto& p : signals.process_set()) {
      double rate = signals.cp().process({p}).GetRate();
      if (rate < minSigFrac * total) {
        if (out) (*out)["smallSignalProc"][bin][p] = {{"sigrate_tot", total}, {"procrate", rate}};
        else std::cout << "Very small signal process. In bin " << bin << " signal process " << p
                       << " has yield " << rate << ". Total signal rate in this bin is " << total << std::endl;
      }
    }
  }
}
}  // namespace

void ValidateShapeUncertaintyDirection(CombineHarvester& cb) { checkDirection(cb, nullptr); }
void ValidateShapeUncertaintyDirection(CombineHarvester& cb, json& out) { checkDirection(cb, &out); }

void ValidateShapeTemplates(CombineHarvester& cb) { checkTemplates(cb, nullptr); }
void ValidateShapeTemplates(CombineHarvester& cb, json& out) { checkTemplates(cb, &out); }

void CheckEmptyShapes(CombineHarvester& cb) { checkEmptyShapes(cb, nullptr); }
void CheckEmptyShapes(CombineHarvester& cb, json& out) { checkEmptyShapes(cb, &out); }

void CheckNormEff(CombineHarvester& cb, double maxNormEff) { checkNorm(cb, maxNormEff, nullptr); }
void CheckNormEff(CombineHarvester& cb, double maxNormEff, json& out) { checkNorm(cb, maxNormEff, &out); }

void CheckEmptyBins(CombineHarvester& cb) { checkEmptyBins(cb, nullptr); }
void CheckEmptyBins(CombineHarvester& cb, json& out) { checkEmptyBins(cb, &out); }

void CheckSizeOfShapeEffect(CombineHarvester& cb) { checkSizeOfShapeEffect(cb, nullptr); }
void CheckSizeOfShapeEffect(CombineHarvester& cb, json& out) { checkSizeOfShapeEffect(cb, &out); }

void CheckSmallSignals(CombineHarvester& cb, double minSigFrac) { checkSignals(cb, minSigFrac, nullptr); }
void CheckSmallSignals(CombineHarvester& cb, double minSigFrac, json& out) { checkSignals(cb, minSigFrac, &out); }

void ValidateCards(CombineHarvester& cb, std::string const& filename, double maxNormEff, double minSigFrac) {
  json out;
  bool shapes = true;
  cb.ForEachProc([&](Process* p) {
    if (p->pdf() || !p->shape()) shapes = false;
  });
  if (shapes) {
    ValidateShapeUncertaintyDirection(cb, out);
    CheckSizeOfShapeEffect(cb, out);
    ValidateShapeTemplates(cb, out);
    CheckEmptyBins(cb, out);
  } else {
    std::cout << "Not a shape-based datacard / shape-based datacard using RooDataHist. Skipping checks on systematic shapes." << std::endl;
  }
  CheckEmptyShapes(cb, out);
  CheckNormEff(cb, maxNormEff, out);
  CheckSmallSignals(cb, minSigFrac, out);
  std::ofstream(filename) << std::setw(4) << out << std::endl;
}
}  // namespace ch
