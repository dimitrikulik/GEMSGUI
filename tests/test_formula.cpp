#include "GEMS3K/m_const_base.h"
#include "GEMS3K/v_detail.h"
#include "s_formula.h"
#include "v_mod.h"

#include <cmath>
#include <cstring>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

void require(bool cond, const std::string &msg) {
  if (!cond)
    throw std::runtime_error("Test assertion failed: " + msg);
}

void requireNear(double actual, double expected, double tol,
                 const std::string &label) {
  if (std::fabs(actual - expected) > tol || !std::isfinite(actual)) {
    throw std::runtime_error(label + ": expected " + std::to_string(expected) +
                             ", got " + std::to_string(actual));
  }
}

struct ICompEntry {
  std::string sym; // up to MAXICNAME chars
  char icClass;    // IC_ELEMENT, IC_OXYGEN, IC_HYDROGEN, IC_CHARGE, IC_SSITE
  short defVal;
};

void buildICTable(const std::vector<ICompEntry> &entries,
                  std::vector<char> &icSymBuf, std::vector<short> &icValBuf) {
  icSymBuf.assign(entries.size() * IC_RKLEN, ' ');
  icValBuf.resize(entries.size());
  for (size_t i = 0; i < entries.size(); ++i) {
    char *rec = icSymBuf.data() + i * IC_RKLEN;
    const size_t n = std::min(entries[i].sym.size(),
                              static_cast<size_t>(MAXICNAME));
    std::memcpy(rec, entries[i].sym.data(), n);
    rec[MAXICNAME] = entries[i].icClass;
    icValBuf[i] = entries[i].defVal;
  }
}

int findTermIndex(const TFormula &f, const std::string &sym,
                  double expectVal = 0.0, bool matchVal = false) {
  for (size_t i = 0; i < f.GetIn(); ++i) {
    std::string cn(f.GetCn(i), MAXICNAME);
    while (!cn.empty() && cn.back() == ' ')
      cn.pop_back();
    if (cn != sym)
      continue;
    if (!matchVal)
      return static_cast<int>(i);
    if (!IsDoubleEmpty(f.GetVal(i)) &&
        std::fabs(f.GetVal(i) - expectVal) <= 1e-9)
      return static_cast<int>(i);
  }
  return -1;
}

void expectInvalidFormula(const char *formula) {
  TFormula f;
  bool threw = false;
  try {
    f.SetFormula(formula);
  } catch (const TError &) {
    threw = true;
  }
  require(threw, std::string("Expected TError for invalid formula: ") + formula);
}

void testUserGoethiteCase() {
  TFormula f;
  f.SetFormula("Goet|1.5|OH0.5@");
  require(f.GetIn() == 4, "Goet|1.5|OH0.5@ should parse into 4 IC terms");

  const int idxGoet = findTermIndex(f, "Goet");
  const int idxO = findTermIndex(f, "O");
  const int idxH = findTermIndex(f, "H");
  const int idxZz = findTermIndex(f, "Zz");
  require(idxGoet >= 0 && idxO >= 0 && idxH >= 0 && idxZz >= 0,
          "All expected IC terms present in Goet|1.5|OH0.5@");

  requireNear(f.GetVal(idxGoet), 1.5, 1e-12, "Goet explicit valence");
  requireNear(f.GetSC(idxGoet), 1.0, 1e-12, "Goet stoichiometry");
  require(IsDoubleEmpty(f.GetVal(idxO)), "O default valence stays empty");
  requireNear(f.GetSC(idxO), 1.0, 1e-12, "O stoichiometry");
  require(IsDoubleEmpty(f.GetVal(idxH)), "H default valence stays empty");
  requireNear(f.GetSC(idxH), 0.5, 1e-12, "H stoichiometry");
  requireNear(f.GetSC(idxZz), 0.0, 1e-12, "Zz charge coefficient");

  std::vector<char> icSym;
  std::vector<short> icVal;
  buildICTable({{"Goet", IC_SSITE, 0},
                {"H", IC_HYDROGEN, 1},
                {"O", IC_OXYGEN, -2},
                {"Zz", IC_CHARGE, 0}},
               icSym, icVal);

  std::vector<double> sml(4, 0.0);
  f.Stm_line(4, sml.data(), icSym.data(), icVal.data());
  requireNear(sml[0], 1.0, 1e-12, "Sml[Goet]");
  requireNear(sml[1], 0.5, 1e-12, "Sml[H]");
  requireNear(sml[2], 1.0, 1e-12, "Sml[O]");
  requireNear(sml[3], 0.0, 1e-12, "Sml[Zz]");
  requireNear(f.GetZ(), 0.0, 1e-12, "Balanced formula charge for Goet|1.5|OH0.5@");
}

void testRealValenceVariants() {
  std::vector<char> icSym;
  std::vector<short> icVal;
  buildICTable({{"Fe", IC_ELEMENT, 2},
                {"Goet", IC_SSITE, 0},
                {"H", IC_HYDROGEN, 1},
                {"O", IC_OXYGEN, -2},
                {"S", IC_ELEMENT, 6},
                {"Zz", IC_CHARGE, 0}},
               icSym, icVal);
  std::vector<double> sml(6, 0.0);

  // <num>.<num> with +, -, unsigned, and leading/trailing dot forms (.<num>, <num>.)
  struct Case {
    const char *formula;
    const char *sym;
    double expectVal;
    double expectZ;
  };
  const Case cases[] = {
      {"Goet|+1.5|OH0.5@", "Goet", 1.5, 0.0},
      {"Goet|+0.5|OH-0.5", "Goet", 0.5, -0.5},
      {"Goet|-0.5|H0.5@", "Goet", -0.5, 0.0},
      {"Goet|.5|OH-0.5", "Goet", 0.5, -0.5},
      {"Goet|-.5|H0.5@", "Goet", -0.5, 0.0},
      {"Goet|+1.|O-", "Goet", 1.0, -1.0},
      {"Goet|+1.|OH@", "Goet", 1.0, 0.0},
      {"Fe|3.|2O3", "Fe", 3.0, 0.0},
      {"Fe|3|2O3", "Fe", 3.0, 0.0},
      {"Fe|+3|OH+2", "Fe", 3.0, 2.0},
      {"S|-2|S|6|O3-2", "S", -2.0, -2.0},
  };

  for (const auto &c : cases) {
    TFormula f;
    f.SetFormula(c.formula);
    const int idx = findTermIndex(f, c.sym, c.expectVal, true);
    require(idx >= 0, std::string("Missing expected valenced term in ") + c.formula);
    requireNear(f.GetVal(idx), c.expectVal, 1e-12, c.formula);
    f.Stm_line(6, sml.data(), icSym.data(), icVal.data());
    requireNear(f.GetZ(), c.expectZ, 1e-9, std::string("Charge Z for ") + c.formula);
  }

  // Explicit |0| and |0.0| must remain distinct from unspecified (DOUBLE_EMPTY)
  {
    TFormula f;
    f.SetFormula("Fe|0|O-2");
    const int idx = findTermIndex(f, "Fe");
    require(idx >= 0 && !IsDoubleEmpty(f.GetVal(idx)),
            "Fe|0| must not be treated as DOUBLE_EMPTY");
    requireNear(f.GetVal(idx), 0.0, 1e-12, "Fe|0| value");
    f.Stm_line(6, sml.data(), icSym.data(), icVal.data());
    requireNear(f.GetZ(), -2.0, 1e-12, "Fe|0|O-2 uses explicit 0 valence instead of default 2");
  }
}

void testMergingAndSeparationOfRealValences() {
  // Equivalent real valences (1.5 and +1.50) merge into one ICTERM entry
  {
    TFormula f;
    f.SetFormula("Goet|1.5|Goet|+1.50|O2H@");
    int goetCount = 0;
    for (size_t i = 0; i < f.GetIn(); ++i) {
      std::string cn(f.GetCn(i), MAXICNAME);
      if (cn.rfind("Goet", 0) == 0)
        ++goetCount;
    }
    require(goetCount == 1, "Equivalent valences |1.5| and |+1.50| should merge");
    const int idx = findTermIndex(f, "Goet");
    requireNear(f.GetSC(idx), 2.0, 1e-12, "Merged Goet stoichiometry");
    requireNear(f.GetVal(idx), 1.5, 1e-12, "Merged Goet valence");
  }

  // Distinct real valences (0.5 and 1.5) stay separate in ICTERM but sum in Stm_line
  {
    TFormula f;
    f.SetFormula("Goet|1.5|Goet|0.5|O2H2@");
    const int idxLow = findTermIndex(f, "Goet", 0.5, true);
    const int idxHigh = findTermIndex(f, "Goet", 1.5, true);
    require(idxLow >= 0 && idxHigh >= 0 && idxLow != idxHigh,
            "Distinct valences |0.5| and |1.5| remain separate terms");

    std::vector<char> icSym;
    std::vector<short> icVal;
    buildICTable({{"Goet", IC_SSITE, 0},
                  {"H", IC_HYDROGEN, 1},
                  {"O", IC_OXYGEN, -2},
                  {"Zz", IC_CHARGE, 0}},
                 icSym, icVal);
    std::vector<double> sml(4, 0.0);
    f.Stm_line(4, sml.data(), icSym.data(), icVal.data());
    requireNear(sml[0], 2.0, 1e-12, "Summed Goet stoichiometry in Stm_line");
    requireNear(f.GetZ(), 0.0, 1e-12, "Balanced Z for Goet|1.5|Goet|0.5|O2H2@");
  }
}

void testLegacyCompatibilityAndInvalidSyntax() {
  std::vector<char> icSym;
  std::vector<short> icVal;
  buildICTable({{"Cl", IC_ELEMENT, -1},
                {"Fe", IC_ELEMENT, 2},
                {"H", IC_HYDROGEN, 1},
                {"Na", IC_ELEMENT, 1},
                {"O", IC_OXYGEN, -2},
                {"Si", IC_ELEMENT, 4},
                {"Zz", IC_CHARGE, 0},
                {"18O", IC_ELEMENT, -2},
                {"3H", IC_ELEMENT, 1}},
               icSym, icVal);

  std::vector<double> sml(9, 0.0);
  {
    TFormula f;
    f.SetFormula("Na+");
    f.Stm_line(9, sml.data(), icSym.data(), icVal.data());
    requireNear(sml[3], 1.0, 1e-12, "Na+ Na");
    requireNear(f.GetZ(), 1.0, 1e-12, "Na+ Z");
  }
  {
    TFormula f;
    f.SetFormula("Cl-");
    f.Stm_line(9, sml.data(), icSym.data(), icVal.data());
    requireNear(sml[0], 1.0, 1e-12, "Cl- Cl");
    requireNear(f.GetZ(), -1.0, 1e-12, "Cl- Z");
  }
  {
    TFormula f;
    f.SetFormula("Fe3Si4O10(OH)2");
    f.Stm_line(9, sml.data(), icSym.data(), icVal.data());
    requireNear(sml[1], 3.0, 1e-12, "Minnesotaite Fe");
    requireNear(sml[5], 4.0, 1e-12, "Minnesotaite Si");
    requireNear(sml[4], 12.0, 1e-12, "Minnesotaite O");
    requireNear(sml[2], 2.0, 1e-12, "Minnesotaite H");
    requireNear(f.GetZ(), 0.0, 1e-12, "Minnesotaite Z");
  }
  {
    TFormula f;
    f.SetFormula("/3/H2/18/O");
    require(f.GetIn() == 2, "Isotopic water /3/H2/18/O parses 2 terms");
  }

  expectInvalidFormula("Goet||O");
  expectInvalidFormula("Goet|+|O");
  expectInvalidFormula("Goet|-|O");
  expectInvalidFormula("Goet|.|O");
  expectInvalidFormula("Goet|1.2.3|O");
  expectInvalidFormula("Goet|1.5a|O");
  expectInvalidFormula("Goet|1.5e2|O");
  expectInvalidFormula("Goet|1.5");
}

} // namespace

int main() {
  testUserGoethiteCase();
  testRealValenceVariants();
  testMergingAndSeparationOfRealValences();
  testLegacyCompatibilityAndInvalidSyntax();
  std::cout << "All TFormula / Formuan real-valence unit tests passed.\n";
  return 0;
}
