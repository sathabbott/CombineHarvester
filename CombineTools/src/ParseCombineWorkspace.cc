#include "CombineHarvester/CombineTools/interface/ParseCombineWorkspace.h"
#include "HiggsAnalysis/CombinedLimit/interface/CMSHistErrorPropagator.h"
#include "HiggsAnalysis/CombinedLimit/interface/CMSHistFuncWrapper.h"
#include <iostream>
#include <memory>
#include <string>
#include <vector>
#include "RooWorkspace.h"
#include "RooSimultaneous.h"
#include "RooCategory.h"
#include "RooAddPdf.h"
#include "RooProdPdf.h"
#include "RooRealSumPdf.h"
#include "RooStats/ModelConfig.h"
#include "CombineHarvester/CombineTools/interface/Logging.h"

namespace ch {
namespace {
// --no-wrappers leaves the individual processes in CMSHistErrorPropagator.
// Import just their views so the workspace copy will own them as usual.
RooArgList processShapes(RooWorkspace& ws, CMSHistErrorPropagator& err) {
  auto shapes = err.wrapperList();
  if (shapes.empty()) {
    for (auto* arg : err.funcList()) {
      auto& func = dynamic_cast<CMSHistFunc&>(*arg);
      auto* x = ws.var(func.getXVar().GetName());
      auto name = std::string(func.GetName()) + "_wrapper";
      if (!x || x != &func.getXVar() || ws.arg(name.c_str()) ||
          ws.arg(func.GetName()) != &func || ws.arg(err.GetName()) != &err)
        throw std::runtime_error(FNERROR("Cannot restore " + name));
      CMSHistFuncWrapper wrapper(name.c_str(), "", *x, func, err, shapes.getSize());
      for (auto key : {"combine.channel", "combine.process"})
        wrapper.setStringAttribute(key, func.getStringAttribute(key));
      if (ws.import(wrapper, RooFit::NoRecursion(), RooFit::Silence()))
        throw std::runtime_error(FNERROR("Cannot import " + name));
      shapes.add(*ws.function(name.c_str()));
    }
  }
  if (shapes.getSize() != err.coefList().getSize())
    throw std::runtime_error(FNERROR("Incomplete autoMCStats process list for " + std::string(err.GetName())));
  return shapes;
}
}  // namespace

void ParseCombineWorkspacePy(CombineHarvester& cb, RooWorkspace const& ws,
                           std::string const& modelcfg,
                           std::string const& data, bool verbose) {
  ParseCombineWorkspace(cb, const_cast<RooWorkspace&>(ws), modelcfg, data, verbose);
}

void ParseCombineWorkspace(CombineHarvester& cb, RooWorkspace& ws,
                           std::string const& modelcfg_name,
                           std::string const& data_name, bool verbose) {
  bool v = verbose;

  RooStats::ModelConfig* cfg =
      dynamic_cast<RooStats::ModelConfig*>(ws.genobj(modelcfg_name.c_str()));
  if (!cfg) {
    throw std::runtime_error(
        FNERROR("Could not get ModelConfig from workspace"));
  }
  RooSimultaneous* pdf = dynamic_cast<RooSimultaneous*>(cfg->GetPdf());
  if (!pdf) {
    throw std::runtime_error(FNERROR("PDF is not a RooSimultaneous"));
  }

  struct ProcInfo {
    std::string proc;
    std::string pdf;
    std::string norm;
  };
  std::map<std::string, std::vector<ProcInfo>> proc_infos;

  RooAbsData *data = ws.data(data_name.c_str());
  if (!data) throw std::runtime_error(FNERROR("Missing dataset " + data_name));
  // Hard-coded the category as "CMS_channel". Could deduce instead...
  std::unique_ptr<TList> split(data->split(RooCategory("CMS_channel", "")));
  for (int i = 0; i < split->GetSize(); ++i) {
    RooAbsData *idat = dynamic_cast<RooAbsData*>(split->At(i));
    std::string const bin = idat->GetName();
    FNLOGC(std::cout, v) << "Found data for category: " << bin << "\n";

    ch::Observation obs;
    obs.set_bin(bin);
    cb.InsertObservation(obs);

    RooAbsReal *ipdf = FindAddPdf(pdf->getPdf(bin.c_str()));
    if (ipdf) {
      std::unique_ptr<RooArgSet> pdf_obs(ipdf->getObservables(data->get()));
      std::unique_ptr<RooAbsData> reduced(idat->reduce(*pdf_obs));
      ws.import(*reduced);
      RooArgList wrappers;
      RooAddPdf *ipdf_add = dynamic_cast<RooAddPdf*>(ipdf);
      RooRealSumPdf *ipdf_sum = dynamic_cast<RooRealSumPdf*>(ipdf);
      RooArgList const* coeffs = nullptr;
      RooArgList const* pdfs = nullptr;
      if (ipdf_add) {
        FNLOGC(std::cout, v) << "Found RooAddPdf: " << ipdf_add->GetName() << "\n";
        coeffs = &(ipdf_add->coefList());
        pdfs = &(ipdf_add->pdfList());
        if (coeffs->getSize() != pdfs->getSize()) {
          throw std::runtime_error(FNERROR("This RooAddPdf is not extended!"));
        }
      }
      if (ipdf_sum) {
        FNLOGC(std::cout, v) << "Found RooRealSumPdf: " << ipdf_sum->GetName() << "\n";
        coeffs = &(ipdf_sum->coefList());
        pdfs = &(ipdf_sum->funcList());
        if (coeffs->getSize() != pdfs->getSize()) {
          throw std::runtime_error(FNERROR("This RooRealSumPdf is not extended!"));
        }
        if (pdfs->getSize() == 1) {
           CMSHistErrorPropagator *err = dynamic_cast<CMSHistErrorPropagator*>(pdfs->at(0));
           if (err) {
             coeffs = &(err->coefList());
             wrappers.add(processShapes(ws, *err));
             pdfs = &wrappers;
           }
        }
      }
      for (int j = 0; j < coeffs->getSize(); ++j) {
        RooAbsReal *jcoeff = dynamic_cast<RooAbsReal*>(coeffs->at(j));
        RooAbsReal *jpdf = dynamic_cast<RooAbsReal*>(pdfs->at(j));
        FNLOGC(std::cout, v) << "Component " << j << "\t" << jcoeff->GetName()
                             << "\t" << jpdf->GetName() << "\n";
        ch::Process proc;
        proc.set_bin(bin);
        auto* name = jpdf->getStringAttribute("combine.process");
        if (!name) throw std::runtime_error(FNERROR("Missing combine.process on " + std::string(jpdf->GetName())));
        proc.set_process(name);
        proc.set_rate(1.);
        proc.set_signal(jcoeff->getAttribute("combine.signal"));
        proc_infos[proc.bin()].push_back(
            {proc.process(), jpdf->GetName(), jcoeff->GetName()});
        cb.InsertProcess(proc);
      }
    }
  }
  cb.AddWorkspace(ws);
  cb.ExtractData(ws.GetName(), "$BIN");
  for (auto const& b : cb.bin_set()) {
    auto cb_bin = cb.cp().bin({b});
    for (auto const& pinfo: proc_infos[b]) {
      cb_bin.cp().process({pinfo.proc}).ExtractPdfs(
          cb, ws.GetName(), pinfo.pdf, pinfo.norm);
    }
  }
}

RooAbsReal* FindAddPdf(RooAbsReal* input) {
  RooAddPdf *as_add = dynamic_cast<RooAddPdf*>(input);
  RooRealSumPdf *as_sum = dynamic_cast<RooRealSumPdf*>(input);
  if (as_add) return as_add;
  if (as_sum) return as_sum;
  RooProdPdf *as_prod = dynamic_cast<RooProdPdf*>(input);
  if (as_prod) {
    RooArgList const& comps = as_prod->pdfList();
    for (int i = 0; i < comps.getSize(); ++i) {
      RooAbsReal* try_add = FindAddPdf(dynamic_cast<RooAbsReal*>(comps.at(i)));
      if (try_add) return try_add;
    }
  }
  return nullptr;
}
}
