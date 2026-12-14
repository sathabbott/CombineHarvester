#include "CombineHarvester/CombineTools/interface/CombineHarvester.h"
#include <algorithm>
#include <functional>
#include <set>
#include <string>
#include <string_view>
#include <unordered_set>
#include <vector>
#include "CombineHarvester/CombineTools/interface/Algorithm.h"

namespace ch {
namespace {

using Strings = std::vector<std::string>;

// Prepare the requested values once for all affected collections. String
// views refer to the caller's vector and never outlive this filter.
template <typename Property, typename... Collections>
void FilterStrings(Strings const& values, bool regex, bool cond,
                   Property get, Collections&... collections) {
  auto apply = [&](auto matches) {
    auto reject = [&](auto const& item) { return cond != matches(get(item)); };
    (ch::erase_if(collections, reject), ...);
  };
  if (regex) {
    std::vector<boost::regex> patterns;
    patterns.reserve(values.size());
    for (auto const& value : values) patterns.emplace_back(value);
    apply([&](std::string const& s) {
      return std::any_of(patterns.begin(), patterns.end(),
                         [&](auto const& pattern) { return boost::regex_match(s, pattern); });
    });
  } else if (values.size() >= 32 && (collections.size() + ...) >= 128) {
    // On small selections a linear scan costs less than building the index.
    std::unordered_set<std::string_view> index;
    index.reserve(values.size());
    index.insert(values.begin(), values.end());
    apply([&](std::string const& s) { return index.count(s) != 0; });
  } else {
    apply([&](std::string const& s) {
      return std::find(values.begin(), values.end(), s) != values.end();
    });
  }
}

}  // namespace

CombineHarvester& CombineHarvester::bin(Strings const& vec, bool cond) {
  FilterStrings(vec, GetFlag("filters-use-regex"), cond,
                std::mem_fn(&Object::bin), procs_, obs_, systs_);
  return *this;
}

CombineHarvester& CombineHarvester::bin_id(
    std::vector<int> const& vec, bool cond) {
  FilterContaining(procs_, vec, std::mem_fn(&Process::bin_id), cond);
  FilterContaining(obs_, vec, std::mem_fn(&Observation::bin_id), cond);
  FilterContaining(systs_, vec, std::mem_fn(&Systematic::bin_id), cond);
  return *this;
}

CombineHarvester& CombineHarvester::process(Strings const& vec, bool cond) {
  FilterStrings(vec, GetFlag("filters-use-regex"), cond,
                std::mem_fn(&Object::process), procs_, systs_);
  return *this;
}

CombineHarvester& CombineHarvester::process_rgx(Strings const& vec, bool cond) {
  FilterStrings(vec, true, cond,
                std::mem_fn(&Object::process), procs_, systs_);
  return *this;
}

CombineHarvester& CombineHarvester::analysis(Strings const& vec, bool cond) {
  FilterStrings(vec, GetFlag("filters-use-regex"), cond,
                std::mem_fn(&Object::analysis), procs_, obs_, systs_);
  return *this;
}

CombineHarvester& CombineHarvester::era(Strings const& vec, bool cond) {
  FilterStrings(vec, GetFlag("filters-use-regex"), cond,
                std::mem_fn(&Object::era), procs_, obs_, systs_);
  return *this;
}

CombineHarvester& CombineHarvester::channel(Strings const& vec, bool cond) {
  FilterStrings(vec, GetFlag("filters-use-regex"), cond,
                std::mem_fn(&Object::channel), procs_, obs_, systs_);
  return *this;
}

CombineHarvester& CombineHarvester::mass(Strings const& vec, bool cond) {
  FilterStrings(vec, GetFlag("filters-use-regex"), cond,
                std::mem_fn(&Object::mass), procs_, obs_, systs_);
  return *this;
}

CombineHarvester& CombineHarvester::attr(Strings const& vec, std::string attr_label, bool cond) {
  FilterStrings(vec, GetFlag("filters-use-regex"), cond,
                [&](auto const& obj) { return obj->attribute(attr_label); }, procs_, obs_, systs_);
  return *this;
}

CombineHarvester& CombineHarvester::syst_name(Strings const& vec, bool cond) {
  FilterStrings(vec, GetFlag("filters-use-regex"), cond,
                std::mem_fn(&Systematic::name), systs_);
  return *this;
}

CombineHarvester& CombineHarvester::syst_type(Strings const& vec, bool cond) {
  FilterStrings(vec, GetFlag("filters-use-regex"), cond,
                std::mem_fn(&Systematic::type), systs_);
  return *this;
}

CombineHarvester& CombineHarvester::signals() {
  auto remove = [](auto const& obj) { return !obj->signal(); };
  ch::erase_if(systs_, remove);
  ch::erase_if(procs_, remove);
  return *this;
}

CombineHarvester& CombineHarvester::backgrounds() {
  auto remove = [](auto const& obj) { return obj->signal(); };
  ch::erase_if(systs_, remove);
  ch::erase_if(procs_, remove);
  return *this;
}

CombineHarvester& CombineHarvester::histograms() {
  auto remove = [](auto const& obj) { return obj->shape() == nullptr; };
  ch::erase_if(obs_, remove);
  ch::erase_if(procs_, remove);
  return *this;
}

CombineHarvester& CombineHarvester::pdfs() {
  ch::erase_if(procs_, [](auto const& obj) { return obj->pdf() == nullptr; });
  return *this;
}

CombineHarvester& CombineHarvester::data() {
  ch::erase_if(obs_, [](auto const& obj) { return obj->data() == nullptr; });
  return *this;
}

std::set<std::string> CombineHarvester::bin_set() {
  return SetFromAll(std::mem_fn(&Object::bin));
}

std::set<int> CombineHarvester::bin_id_set() {
  return SetFromAll(std::mem_fn(&Object::bin_id));
}

std::set<std::string> CombineHarvester::process_set() {
  auto result = SetFromProcs(std::mem_fn(&Object::process));
  for (auto const& syst : systs_) result.insert(syst->process());
  return result;
}

std::set<std::string> CombineHarvester::analysis_set() {
  return SetFromAll(std::mem_fn(&Object::analysis));
}

std::set<std::string> CombineHarvester::era_set() {
  return SetFromAll(std::mem_fn(&Object::era));
}

std::set<std::string> CombineHarvester::channel_set() {
  return SetFromAll(std::mem_fn(&Object::channel));
}

std::set<std::string> CombineHarvester::mass_set() {
  return SetFromAll(std::mem_fn(&Object::mass));
}

std::set<std::string> CombineHarvester::syst_name_set() {
  return SetFromSysts(std::mem_fn(&Systematic::name));
}

std::set<std::string> CombineHarvester::syst_type_set() {
  return SetFromSysts(std::mem_fn(&Systematic::type));
}

}  // namespace ch
