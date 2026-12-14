#include "CombineHarvester/CombineTools/interface/CombineHarvester.h"
#include "HiggsAnalysis/CombinedLimit/interface/CMSHistFuncWrapper.h"
#include <vector>
#include <map>
#include <string>
#include <string_view>
#include <iostream>
#include <utility>
#include <set>
#include <fstream>
#include "boost/lexical_cast.hpp"
#include "boost/algorithm/string.hpp"
#include "boost/range/algorithm_ext/erase.hpp"
#include "boost/range/algorithm/find.hpp"
#include "boost/format.hpp"
#include "TDirectory.h"
#include "TH1.h"
#include "TH2.h"
#include "CombineHarvester/CombineTools/interface/Observation.h"
#include "CombineHarvester/CombineTools/interface/Process.h"
#include "CombineHarvester/CombineTools/interface/Systematic.h"
#include "CombineHarvester/CombineTools/interface/Parameter.h"
#include "CombineHarvester/CombineTools/interface/MakeUnique.h"
#include "CombineHarvester/CombineTools/interface/Utilities.h"
#include "CombineHarvester/CombineTools/interface/Algorithm.h"

// #include "TMath.h"
// #include "boost/format.hpp"
// #include "Utilities/interface/FnPredicates.h"
// #include "Math/QuantFuncMathCore.h"

namespace ch {

namespace {
using Processes = std::vector<std::shared_ptr<Process>>;
using Systematics = std::vector<std::shared_ptr<Systematic>>;

using ProcessKey = std::pair<std::string_view, std::string_view>;
using ProcessIndex = std::map<ProcessKey, std::vector<unsigned>>;

ProcessIndex indexProcesses(Processes const& procs) {
  ProcessIndex by_name;
  for (unsigned j = 0; j < procs.size(); ++j)
    by_name[{procs[j]->bin(), procs[j]->process()}].push_back(j);
  return by_name;
}

// Preserve the order of both inputs, including duplicate processes. The
// index narrows the search. MatchingProcess still checks all eight fields.
template <typename F>
void forEachMatch(Processes const& procs, Systematics const& systs, F visit) {
  if (procs.empty() || systs.empty()) return;
  auto check = [&](unsigned i, unsigned j) {
    if (MatchingProcess(*systs[i], *procs[j])) visit(i, j);
  };
  // A scan is faster for the one-to-three-process selections used by GetShape.
  if (procs.size() <= 3) {
    for (unsigned i = 0; i < systs.size(); ++i)
      for (unsigned j = 0; j < procs.size(); ++j) check(i, j);
    return;
  }

  auto const by_name = indexProcesses(procs);
  for (unsigned i = 0; i < systs.size(); ++i) {
    auto found = by_name.find({systs[i]->bin(), systs[i]->process()});
    if (found != by_name.end())
      for (auto j : found->second) check(i, j);
  }
}
}  // namespace

CombineHarvester::ProcSystMap CombineHarvester::GenerateProcSystMap() {
  ProcSystMap lookup(procs_.size());
  if (!procs_.empty()) {
    for (auto& row : lookup) row.reserve(systs_.size() / procs_.size());
  }
  forEachMatch(procs_, systs_, [&](unsigned i, unsigned j) {
    lookup[j].push_back(systs_[i].get());
  });
  return lookup;
}

double CombineHarvester::GetUncertainty() {
  auto lookup = GenerateProcSystMap();
  double err_sq = 0.0;
  for (auto param_it : params_) {
    double backup = param_it.second->val();
    param_it.second->set_val(backup+param_it.second->err_d());
    double rate_d = this->GetRateInternal(lookup, param_it.first);
    param_it.second->set_val(backup+param_it.second->err_u());
    double rate_u = this->GetRateInternal(lookup, param_it.first);
    double err = std::fabs(rate_u-rate_d) / 2.0;
    err_sq += err * err;
    param_it.second->set_val(backup);
  }
  return std::sqrt(err_sq);
}

double CombineHarvester::GetUncertainty(RooFitResult const* fit,
                                        unsigned n_samples) {
  return GetUncertainty(*fit, n_samples);
}

namespace {
template <typename F>
void forEachSample(CombineHarvester& cb, RooFitResult const& fit, unsigned n_samples, F evaluate) {
  auto backup = cb.GetParameters();
  // Keep the initial draw. It creates the list that randomizePars updates
  // in place, and consuming it preserves the sequence for a fixed seed.
  std::vector<std::pair<RooRealVar const*, Parameter*>> parameters;
  for (auto* arg : fit.randomizePars()) {
    auto* param = cb.GetParameter(arg->GetName());
    if (param) parameters.emplace_back(&dynamic_cast<RooRealVar const&>(*arg), param);
  }
  try {
    for (unsigned i = 0; i < n_samples; ++i) {
      fit.randomizePars();
      for (auto const& [var, param] : parameters) param->set_val(var->getVal());
      evaluate(i);
    }
  } catch (...) {
    cb.UpdateParameters(backup);
    throw;
  }
  cb.UpdateParameters(backup);
}
}  // namespace

double CombineHarvester::GetUncertainty(RooFitResult const& fit,
                                        unsigned n_samples) {
  auto lookup = GenerateProcSystMap();
  double rate = GetRateInternal(lookup);
  double err_sq = 0.0;
  forEachSample(*this, fit, n_samples, [&](unsigned) {
    double err = std::fabs(GetRateInternal(lookup) - rate);
    err_sq += err * err;
  });
  return std::sqrt(err_sq / double(n_samples));
}

TH1F CombineHarvester::GetShapeWithUncertainty() {
  auto lookup = GenerateProcSystMap();
  TH1F shape = GetShapeInternal(lookup);
  for (int i = 1; i <= shape.GetNbinsX(); ++i) {
    shape.SetBinError(i, 0.0);
  }
  for (auto param_it : params_) {
    double backup = param_it.second->val();
    param_it.second->set_val(backup+param_it.second->err_d());
    TH1F shape_d = this->GetShapeInternal(lookup, param_it.first);
    param_it.second->set_val(backup+param_it.second->err_u());
    TH1F shape_u = this->GetShapeInternal(lookup, param_it.first);
    for (int i = 1; i <= shape.GetNbinsX(); ++i) {
      double err =
          std::fabs(shape_u.GetBinContent(i) - shape_d.GetBinContent(i)) / 2.0;
      shape.SetBinError(i, err*err + shape.GetBinError(i));
    }
    param_it.second->set_val(backup);
  }
  for (int i = 1; i <= shape.GetNbinsX(); ++i) {
    shape.SetBinError(i, std::sqrt(shape.GetBinError(i)));
  }
  return shape;
}

TH1F CombineHarvester::GetShapeWithUncertainty(RooFitResult const* fit,
                                               unsigned n_samples) {
  return GetShapeWithUncertainty(*fit, n_samples);
}

TH1F CombineHarvester::GetShapeWithUncertainty(RooFitResult const& fit,
                                               unsigned n_samples) {
  auto lookup = GenerateProcSystMap();
  TH1F shape = GetShapeInternal(lookup);
  TH1F yield_sum;
  shape.Copy(yield_sum);
  int n_bins = shape.GetNbinsX();
  std::vector<std::vector<float>> sample_yields_perbin(n_bins, std::vector<float>(n_samples));

  for (int i = 1; i <= n_bins; ++i) {
    shape.SetBinError(i, 0.0);
    yield_sum.SetBinContent(i, 0.0);
  }
  forEachSample(*this, fit, n_samples, [&](unsigned i) {
    TH1F rand_shape = GetShapeInternal(lookup);
    for (int j = 1; j <= n_bins; ++j) {
      double yield = rand_shape.GetBinContent(j);
      sample_yields_perbin[j-1][i] = yield;
      yield_sum.SetBinContent(j, yield_sum.GetBinContent(j) + yield);
    }
  });
  for (int i = 1; i <= n_bins; ++i) {
    double yield_mean = yield_sum.GetBinContent(i) / double(n_samples);
    for (auto x : sample_yields_perbin[i-1]) {
      double err = std::fabs(x - yield_mean);
      shape.SetBinError(i, err * err + shape.GetBinError(i));
    }
    shape.SetBinError(i, std::sqrt(shape.GetBinError(i) / double(n_samples)));
  }
  return shape;
}

TH2F CombineHarvester::GetRateCovariance(RooFitResult const& fit,
                                         unsigned n_samples) {
  int const n = procs_.size();
  TH2F res("covariance", "covariance", n, 0, n, n, 0, n);
  bool const show_bin = bin_set().size() > 1;
  auto const lookup = GenerateProcSystMap();
  // A row denotes the bin/process selection, including any repeated masses.
  // All matching systematics already have the same bin and process name.
  auto const regex = GetFlag("filters-use-regex");
  auto const by_name = regex ? ProcessIndex{} : indexProcesses(procs_);
  std::vector<std::vector<unsigned>> selections(n);
  std::vector<float> nominal(n);  // Preserve the precision of the original TH1F.
  std::vector<double> delta(n);
  auto rate = [&](int i) {
    double total = 0.;
    for (auto j : selections[i]) total += ScaledRate(procs_[j]->rate(), lookup[j]);
    return total;
  };
  for (int i = 0; i < n; ++i) {
    auto const& p = *procs_[i];
    if (regex) {
      boost::regex bin(p.bin()), process(p.process());
      for (unsigned j = 0; j < procs_.size(); ++j) {
        if (boost::regex_match(procs_[j]->bin(), bin) && boost::regex_match(procs_[j]->process(), process))
          selections[i].push_back(j);
      }
    } else {
      selections[i] = by_name.at({p.bin(), p.process()});
    }
    nominal[i] = rate(i);
    if (n_samples) {
      auto label = show_bin ? p.bin() + "," + p.process() : p.process();
      res.GetXaxis()->SetBinLabel(i + 1, label.c_str());
      res.GetYaxis()->SetBinLabel(n - i, label.c_str());
    }
  }

  forEachSample(*this, fit, n_samples, [&](unsigned) {
    // Each selection has just one rate for this draw. Reuse it across
    // the row and column, retaining the order of the float accumulations.
    for (int i = 0; i < n; ++i)
      delta[i] = rate(i) - nominal[i];
    for (int i = 0; i < n; ++i) {
      float* row = res.GetArray() + res.GetBin(1, n - i);
      for (int j = 0; j < n; ++j) row[j] += delta[i] * delta[j];
    }
  });
  // The direct updates replace one SetBinContent call per bin and draw.
  res.SetEntries(double(n) * n * n_samples);
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j)
      res.SetBinContent(j + 1, n - i, res.GetBinContent(j + 1, n - i) / double(n_samples));
  return res;
}

TH2F CombineHarvester::GetRateCorrelation(RooFitResult const& fit,
                                          unsigned n_samples) {
  TH2F res = GetRateCovariance(fit, n_samples);
  res.SetName("correlation");
  res.SetTitle("correlation");
  int const n = res.GetNbinsX();
  std::vector<double> sigma(n);
  for (int i = 0; i < n; ++i)
    sigma[i] = std::sqrt(res.GetBinContent(i + 1, n - i));
  for (int i = 0; i < n; ++i) {
    for (int j = 0; j < n; ++j)
      res.SetBinContent(j + 1, n - i, res.GetBinContent(j + 1, n - i) / (sigma[i] * sigma[j]));
  }
  return res;
}

double CombineHarvester::GetRate() {
  auto lookup = GenerateProcSystMap();
  return GetRateInternal(lookup);
}

TH1F CombineHarvester::GetShape() {
  auto lookup = GenerateProcSystMap();
  return GetShapeInternal(lookup);
}

double CombineHarvester::ScaledRate(double rate, std::vector<Systematic const*> const& systs) const {
  for (auto* sys : systs) {
    if (sys->type() == "rateParam") continue;
    double x = params_.at(sys->name())->val() * sys->scale();
    rate *= sys->asymm() ? logKappaForX(x, sys->value_d(), sys->value_u())
                         : std::pow(sys->value_u(), x);
  }
  return rate;
}

namespace {
// A PDF can have parameters outside the list of systematics.
bool affected(Process const& proc, std::vector<Systematic const*> const& systs, std::string const& name) {
  return name.empty() || proc.pdf() || ch::any_of(systs, [&](auto* sys) { return sys->name() == name; });
}

// Combine releases without canUseBinCache keep the usual RooFit evaluation.
[[maybe_unused]] FastHisto const* binCache(RooAbsReal const&, RooRealVar const&) { return nullptr; }
template <typename T>
auto binCache(T const& shape, RooRealVar const& x) -> decltype(shape.canUseBinCache(x), &shape.cache()) {
  return shape.canUseBinCache(x) ? &shape.cache() : nullptr;
}
}  // namespace

double CombineHarvester::GetRateInternal(ProcSystMap const& lookup,
    std::string const& single_sys) {
  double rate = 0.;
  for (unsigned i = 0; i < procs_.size(); ++i) {
    double p_rate = procs_[i]->rate();
    if (affected(*procs_[i], lookup[i], single_sys)) rate += ScaledRate(p_rate, lookup[i]);
  }
  return rate;
}

TH1F CombineHarvester::GetShapeInternal(ProcSystMap const& lookup,
    std::string const& single_sys) {
  TH1F shape;
  bool shape_init = false;
  auto add = [&](TH1F& part, double rate) {
    part.Scale(rate);
    if (!shape_init) {
      part.Copy(shape);
      shape.Reset();
      shape_init = true;
    }
    shape.Add(&part);
  };

  for (unsigned i = 0; i < procs_.size(); ++i) {
    if (!affected(*procs_[i], lookup[i], single_sys)) continue;
    double p_rate = procs_[i]->rate();
    if (procs_[i]->shape() || procs_[i]->data()) {
      TH1F proc_shape = procs_[i]->ShapeAsTH1F();
      for (auto sys_it : lookup[i]) {
        if (sys_it->type() == "rateParam") {
          continue;  // don't evaluate this for now
        }
        auto param_it = params_.find(sys_it->name());
        if (param_it == params_.end()) {
          throw std::runtime_error(
              FNERROR("Parameter " + sys_it->name() +
                      " not found in CombineHarvester instance"));
        }
        double x = param_it->second->val();
        if (sys_it->asymm()) {
          p_rate *= logKappaForX(x * sys_it->scale(), sys_it->value_d(),
                                 sys_it->value_u());
          if (sys_it->type() == "shape" || sys_it->type() == "shapeN2" ||
              sys_it->type() == "shapeU") {
            bool linear = true;
            if (sys_it->type() == "shapeN2") linear = false;
            if (sys_it->shape_u() && sys_it->shape_d()) {
              ShapeDiff(x * sys_it->scale(), &proc_shape, procs_[i]->shape(),
                        sys_it->shape_d(), sys_it->shape_u(), linear);
            }
            if (sys_it->data_u() && sys_it->data_d()) {
              RooDataHist const* nom =
                  dynamic_cast<RooDataHist const*>(procs_[i]->data());
              if (nom) {
                ShapeDiff(x * sys_it->scale(), &proc_shape, nom,
                          sys_it->data_d(), sys_it->data_u());
              }
            }
          }
        } else {
          p_rate *= std::pow(sys_it->value_u(), x * sys_it->scale());
        }
      }
      for (int b = 1; b <= proc_shape.GetNbinsX(); ++b) {
        if (proc_shape.GetBinContent(b) < 0.) proc_shape.SetBinContent(b, 0.);
      }
      add(proc_shape, p_rate);
    } else if (procs_[i]->pdf()) {
      if (!procs_[i]->observable()) {
        RooAbsData const* data_obj = FindMatchingData(procs_[i].get());
        std::string var_name = "CMS_th1x";
        if (data_obj) var_name = data_obj->get()->first()->GetName();
        procs_[i]->set_observable((RooRealVar *)procs_[i]->pdf()->findServer(var_name.c_str()));
      }
      TH1::AddDirectory(false);
      auto& x = *procs_[i]->observable();
      auto const& pdf = *procs_[i]->pdf();
      std::unique_ptr<TH1> tmp(x.createHistogram(""));
      auto* wrapper = dynamic_cast<CMSHistFuncWrapper const*>(&pdf);
      auto* cache = wrapper ? binCache(*wrapper, x) : nullptr;
      for (int b = 1; b <= tmp->GetNbinsX(); ++b) {
        double center = tmp->GetBinCenter(b);
        // Finish on the same observable value as a full scan.
        if (cache && b < tmp->GetNbinsX()) {
          double value = cache->GetAt(center);
          if (std::isfinite(value) && !RooAbsReal::numEvalErrors()) {
            tmp->SetBinContent(b, tmp->GetBinWidth(b) * value);
            continue;
          }
        }
        x.setVal(center);
        tmp->SetBinContent(b, tmp->GetBinWidth(b) * pdf.getVal());
      }
      auto& proc_shape = dynamic_cast<TH1F&>(*tmp);
      auto* aspdf = dynamic_cast<RooAbsPdf const*>(&pdf);
      if ((!aspdf || !aspdf->selfNormalized()) && proc_shape.Integral() > 0.)
        proc_shape.Scale(1. / proc_shape.Integral());
      add(proc_shape, ScaledRate(p_rate, lookup[i]));
    }
  }
  return shape;
}

double CombineHarvester::GetObservedRate() {
  double rate = 0.0;
  for (unsigned i = 0; i < obs_.size(); ++i) {
    rate += obs_[i]->rate();
  }
  return rate;
}

TH1F CombineHarvester::GetObservedShape() {
  TH1F shape;
  bool shape_init = false;

  for (unsigned i = 0; i < obs_.size(); ++i) {
    TH1F proc_shape;
    double p_rate = obs_[i]->rate();
    if (obs_[i]->shape()) {
      proc_shape = obs_[i]->ShapeAsTH1F();
    } else if (obs_[i]->data()) {
      TH1F* tmp = dynamic_cast<TH1F*>(obs_[i]->data()->createHistogram(
          "", *(RooRealVar*)obs_[i]->data()->get()->first()));
      tmp->Sumw2(false);
      tmp->SetBinErrorOption(TH1::kPoisson);
      proc_shape = *tmp;
      delete tmp;
      proc_shape.Scale(1. / proc_shape.Integral());
    }
    proc_shape.Scale(p_rate);
    if (!shape_init) {
      proc_shape.Copy(shape);
      shape.Reset();
      shape_init = true;
    }
    shape.Add(&proc_shape);
  }
  return shape;
}

void CombineHarvester::ShapeDiff(double x,
    TH1F * target,
    TH1 const* nom,
    TH1 const* low,
    TH1 const* high,
    bool linear) {
  double fx = smoothStepFunc(x);
  for (int i = 1; i <= target->GetNbinsX(); ++i) {
    float h = high->GetBinContent(i);
    float l = low->GetBinContent(i);
    float n = nom->GetBinContent(i);
    if (!linear) {
      float t = target->GetBinContent(i);
      target->SetBinContent(i, t > 0. ? std::log(t) : -999.);
      h = (h > 0. && n > 0.) ? std::log(h/n) : 0.;
      l = (l > 0. && n > 0.) ? std::log(l/n) : 0.;
      target->SetBinContent(i, target->GetBinContent(i) +
                                   0.5 * x * ((h - l) + (h + l) * fx));
      target->SetBinContent(i, std::exp(target->GetBinContent(i)));
    } else {
      target->SetBinContent(i, target->GetBinContent(i) +
                                   0.5 * x * ((h - l) + (h + l - 2. * n) * fx));
    }
  }
}

void CombineHarvester::ShapeDiff(double x,
    TH1F * target,
    RooDataHist const* nom,
    RooDataHist const* low,
    RooDataHist const* high) {
  double fx = smoothStepFunc(x);
  for (int i = 1; i <= target->GetNbinsX(); ++i) {
    high->get(i-1);
    low->get(i-1);
    nom->get(i-1);
    // The RooDataHists are not scaled to unity (unlike in the TH1 case above)
    // so we have to normalise the bin contents on the fly
    float h = high->weight() / high->sumEntries();
    float l = low->weight() / low->sumEntries();
    float n = nom->weight() / nom->sumEntries();
    target->SetBinContent(i, target->GetBinContent(i) +
                                 0.5 * x * ((h - l) + (h + l - 2. * n) * fx));
  }
}

// void CombineHarvester::SetParameters(std::vector<ch::Parameter> params) {
//   params_.clear();
//   for (unsigned i = 0; i < params.size(); ++i) {
//     params_[params[i].name()] = std::make_shared<ch::Parameter>(params[i]);
//   }
// }

void CombineHarvester::RenameParameter(std::string const& oldname,
                                       std::string const& newname) {
  auto it = params_.find(oldname);
  if (it != params_.end()) {
    params_[newname] = it->second;
    params_[newname]->set_name(newname);
    params_.erase(it);
  }
}

ch::Parameter const* CombineHarvester::GetParameter(
    std::string const& name) const {
  auto it = params_.find(name);
  if (it != params_.end()) {
    return it->second.get();
  } else {
    return nullptr;
  }
}

ch::Parameter* CombineHarvester::GetParameter(std::string const& name) {
  auto it = params_.find(name);
  if (it != params_.end()) {
    return it->second.get();
  } else {
    return nullptr;
  }
}

void CombineHarvester::UpdateParameters(
    std::vector<ch::Parameter> const& params) {
  for (unsigned i = 0; i < params.size(); ++i) {
    auto it = params_.find(params[i].name());
    if (it != params_.end()) {
      it->second->set_val(params[i].val());
      it->second->set_err_d(params[i].err_d());
      it->second->set_err_u(params[i].err_u());
    } else {
      if (verbosity_ >= 1) {
        LOGLINE(log(), "Parameter " + params[i].name() + " is not defined");
      }
    }
  }
}

void CombineHarvester::UpdateParameters(RooFitResult const& fit) {
  for (int i = 0; i < fit.floatParsFinal().getSize(); ++i) {
    RooRealVar const* var =
        dynamic_cast<RooRealVar const*>(fit.floatParsFinal().at(i));
    // check for failed cast here
    auto it = params_.find(std::string(var->GetName()));
    if (it != params_.end()) {
      it->second->set_val(var->getVal());
      it->second->set_err_d(var->getErrorLo());
      it->second->set_err_u(var->getErrorHi());
    } else {
      if (verbosity_ >= 1) {
        LOGLINE(log(),
                "Parameter " + std::string(var->GetName()) + " is not defined");
      }
    }
  }
}

void CombineHarvester::UpdateParameters(RooFitResult const* fit) {
  UpdateParameters(*fit);
}

std::vector<ch::Parameter> CombineHarvester::GetParameters() const {
  std::vector<ch::Parameter> params;
  for (auto const& it : params_) {
    params.push_back(*(it.second));
  }
  return params;
}

namespace {
// Bin changes can alter rates. Scale the variations to the old rate before
// transforming them, then normalize them against the new process histogram.
template <typename F>
void transformShapes(Processes const& procs, std::vector<std::shared_ptr<Observation>> const& obs,
                     Systematics const& systs, F transform) {
  std::vector<double> rates(procs.size());
  std::vector<std::unique_ptr<TH1>> scaled(procs.size());
  for (unsigned j = 0; j < procs.size(); ++j) {
    auto& proc = *procs[j];
    if (!proc.shape()) continue;
    auto h = proc.ClonedScaledShape();
    rates[j] = proc.no_norm_rate();
    transform(h, h->GetNbinsX());
    proc.set_shape(std::move(h), true);
    scaled[j] = proc.ClonedScaledShape();
  }
  for (auto const& data : obs) {
    if (!data->shape()) continue;
    auto h = data->ClonedScaledShape();
    transform(h, h->GetNbinsX());
    data->set_shape(std::move(h), true);
  }

  // As in the original scan, the last matching process sets the scale.
  std::vector<unsigned> owner(systs.size(), procs.size());
  forEachMatch(procs, systs, [&](unsigned i, unsigned j) { owner[i] = j; });
  for (unsigned i = 0; i < systs.size(); ++i) {
    auto& sys = *systs[i];
    if (!sys.shape_u() || !sys.shape_d()) continue;
    auto up = sys.ClonedShapeU();
    auto down = sys.ClonedShapeD();
    auto j = owner[i];
    auto nominal = j < procs.size() ? scaled[j].get() : nullptr;
    if (nominal) {
      up->Scale(sys.value_u() * rates[j]);
      down->Scale(sys.value_d() * rates[j]);
    }
    int bins = up->GetNbinsX();
    transform(up, bins);
    transform(down, bins);
    sys.set_shapes(std::move(up), std::move(down), nominal);
  }
}
}  // namespace

void CombineHarvester::VariableRebin(std::vector<double> bins) {
  transformShapes(procs_, obs_, systs_, [&](std::unique_ptr<TH1>& h, int) {
    TH1* rebinned = h->Rebin(bins.size() - 1, "", bins.data());
    if (rebinned != h.get()) h.reset(rebinned);
  });
}

void CombineHarvester::ZeroBins(double min, double max) {
  transformShapes(procs_, obs_, systs_, [&](std::unique_ptr<TH1>& h, int bins) {
    for (int i = 1; i <= bins; ++i) {
      if (h->GetBinLowEdge(i) >= min && h->GetBinLowEdge(i + 1) <= max) {
        h->SetBinContent(i, 0.);
        h->SetBinError(i, 0.);
      }
    }
  });
}

void CombineHarvester::SetPdfBins(unsigned nbins) {
  for (unsigned i = 0; i < procs_.size(); ++i) {
    std::set<std::string> binning_vars;
    if (procs_[i]->pdf()) {
      RooAbsData const* data_obj = FindMatchingData(procs_[i].get());
      std::string var_name = "CMS_th1x";
      if (data_obj) var_name = data_obj->get()->first()->GetName();
      binning_vars.insert(var_name);
    }
    for (auto & it : wspaces_) {
      for (auto & var : binning_vars) {
        RooRealVar* avar =
            dynamic_cast<RooRealVar*>(it.second->var(var.c_str()));
        if (avar) avar->setBins(nbins);
      }
    }
  }
}

// This implementation "borowed" from
// HiggsAnalysis/CombinedLimit/src/ProcessNormalization.cc
double CombineHarvester::logKappaForX(double x, double k_low,
                                      double k_high) const {
  if (k_high == 0. || k_low == 0.) {
    if (verbosity_ >= 1) {
      LOGLINE(log(), "Have kappa=0.0 (scaling ill-defined), returning 1.0");
    }
    return 1.;
  }
  if (fabs(x) >= 0.5)
    return (x >= 0 ? std::pow(k_high, x) : std::pow(k_low, -1.0 * x));
  // interpolate between log(kappaHigh) and -log(kappaLow)
  //    logKappa(x) = avg + halfdiff * h(2x)
  // where h(x) is the 3th order polynomial
  //    h(x) = (3 x^5 - 10 x^3 + 15 x)/8;
  // chosen so that h(x) satisfies the following:
  //      h (+/-1) = +/-1
  //      h'(+/-1) = 0
  //      h"(+/-1) = 0
  double logKhi = std::log(k_high);
  double logKlo = -std::log(k_low);
  double avg = 0.5 * (logKhi + logKlo), halfdiff = 0.5 * (logKhi - logKlo);
  double twox = x + x, twox2 = twox * twox;
  double alpha = 0.125 * twox * (twox2 * (3 * twox2 - 10.) + 15.);
  double ret = avg + alpha * halfdiff;
  return std::exp(ret * x);
}

void CombineHarvester::SetGroup(std::string const& name,
                                std::vector<std::string> const& patterns) {
  std::vector<boost::regex> rgx;
  for (auto const& pt : patterns) rgx.emplace_back(pt);
  for (auto it = params_.begin(); it != params_.end(); ++it) {
    std::string par = it->first;
    auto & groups = it->second->groups();
    if (groups.count(name)) continue;
    if (ch::contains_rgx(rgx, par)) {
      groups.insert(name);
    };
  }
}

void CombineHarvester::RemoveGroup(std::string const& name,
                                   std::vector<std::string> const& patterns) {
  std::vector<boost::regex> rgx;
  for (auto const& pt : patterns) rgx.emplace_back(pt);
  for (auto it = params_.begin(); it != params_.end(); ++it) {
    std::string par = it->first;
    auto & groups = it->second->groups();
    if (!groups.count(name)) continue;
    if (ch::contains_rgx(rgx, par)) {
      groups.erase(name);
    };
  }
}

void CombineHarvester::RenameGroup(std::string const& oldname,
                                   std::string const& newname) {
  for (auto it = params_.begin(); it != params_.end(); ++it) {
    auto & groups = it->second->groups();
    if (groups.count(oldname)) {
      groups.erase(oldname);
      groups.insert(newname);
    }
  }
}

void CombineHarvester::AddDatacardLineAtEnd(std::string const& line) {
  post_lines_.push_back(line);
}

void CombineHarvester::ClearDatacardLinesAtEnd() {
  post_lines_.clear();
}
}
