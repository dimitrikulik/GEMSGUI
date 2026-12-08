//-------------------------------------------------------------------
// $Id: m_phase.h 2115 2012-05-10 20:54:59Z kulik $
//
// Declaration of TPhase class, config and calculation functions
//
// Rewritten from C to C++ by S.Dmytriyeva
// Copyright (C) 1995-2013 S.Dmytriyeva, D.Kulik, T. Wagner
//
// This file is part of a GEM-Selektor library for thermodynamic
// modelling by Gibbs energy minimization
// Uses: GEM-Selektor GUI GUI DBMS library, gems/lib/gemvizor.lib
//
// This file may be distributed under the GPL v.3 license

//
// See http://gems.web.psi.ch/ for more information
// E-mail: gems2.support@psi.ch
//-------------------------------------------------------------------
//
#ifndef _m_phase_h_
#define _m_phase_h_

#include "v_module.h"

const int MAXPHSYMB = 8, MAXPHGROUP = 16, MAXPNCOEF = 8192;
//           QPSIZE = 180, // earlier 20, 40 SD oct 2005
//           QDSIZE = 60;

typedef struct {        // Description of PHASE record (old part)
  char pst_[MAXSYMB],   // Phase aggregate state
      symb_[MAXPHSYMB], // Symbol of phase definition
      nam_[MAXPHNAME],  // Name of phase
      cls_[MAXSYMB],    // Class of phase
      grp_[MAXPHGROUP], // Record key comment to phase definition

      //  old:  sol_t[6],
      sol_t[6], // Phase (solution) type { IGMTVKRLWFPBED123HYSQZAUOX } or { N }
                //         Mode of calculation of DC non-ideality parameters {
                //         NTX } Mode of calculation of phase non-ideality
                //         parameters { NTX } Mode of calculation of DC activity
                //         coefficients { NSI }
                //	  One group of equations for all DC {U},one group per DC
                //{P},no {N}
                //         Type of mixing rule in EoS models { WCT } or of
                //         generic sorption model architecture { BE } new

      PphC,  // Default class of phase in the system {agpmlsxiyzdh} layered {}
      Ppnc,  // Flag for 'ph_cf' array for phase-related input parameters {+*-}
      Psco,  // Flag for 'dc_cf' array for DC-related parameters {+*-}
      PpEq,  // Flag for text field for phase-related equations 'PhEq' {+*-}
      PdEq,  // Flag for text field for DC-related equations 'DcEq' {+*-}
      PFsuT, // Flag for vector of surface type fractions 'PFsuT' {+*-}
      Pinternal1, // Extract parameters from DComp/ReacDC records and refresh DC
                  // class codes? not saved to DB
      Pdqf,       // new: flag for dqfp array for DC-related DQF parameter
                  // coefficients {+*-}
      Prcp,  // new: flag for rcpp array for DC-related reciprocal parameter
             // coefficients {+*-}
      PlPhl, // new: flag for list of record keys of linked phases, cf. lPh,
             // lPhC {+*-}
      Psol,  /// TW new: flag for solvent interaction coefficients
      Pdiel, /// TW new: flag for dielectric constant coefficients
      Pdh,   /// TW new: flag for generic DH coefficients
      Pres1, // new: reserved

      // TSorpMod stuff
      PEIpc, // new: flag for EIpc array of EIL model parameter coefficients
             // {+*-}
      PCDc,  // new: flag for CDc array of CD model parameter coefficients {+*-}
      PIsoC, // new: flag for IsoC array of isotherm parameter coefficients per
             // DC {+*-}
      PIsoS, // new: flag for IsoS array of isotherm parameter coefficients per
             // surface site {+*-}
      PsDiS, // new: flag for sDiS array of denticity and surface site indexes
             // {+*-}
      Pres2, // new: reserved

      // TKinMet stuff
      PrpCon,  /// flag for rpCon array of kinetic rate constants, feSAr, ocPRk
               /// arrays {+*-}
      PumpCon, /// flag for umpCon array of uptake model parameters {+*-}
      PapCon,  /// new: flag for lDCr and apCon arrays for parameters of species
               /// involved in activity product terms

      kin_t[8], // was 6 now 8!
      // new:    Type of sorption/ionex/polyelectrolyte isotherm model { N ... }
      // new:    Type of sorption EIL model { N ...  }
      /// Type code of the kinetics/metastability model  { N T W ... TBD }
      /// Code of direction of the kinetic process to the rate model applies { N
      /// D P G B ... TBD } Type code of the uptake kinetics model { N E M ...
      /// TBD } Type of metastability links of this phase to other phases { N S
      /// P M ... TBD } Type of particle/pore size distribution and specific
      /// surface area correction { N U B ... } Code of specific MWR kinetic
      /// rate model equation { N ... }

      name[MAXFORMULA], // Full name of phase
      notes[MAXFORMULA] // Comments
      ;
  short nDC, // N of DC in phase definition >= 1
      Nsd,   //  N of references to Data Sources  <= 4
      ncpN,  // Number of interaction parameters (rows in pnc and ipx tables)
      ncpM,  // Number of coefficients per IP (cols in pnc table)
      npxM,  // Maximum order of interaction parameters (cols in ipx, to set up
             // on remake)
      nscM,  // Number of parameters per solution phase species (cols in scoef
             // table)
      NsuT, // N of (surface) types (patches) or faces (to set up on remake, max
            // 6)
      nMoi, // Number of different substituent moieties in multi-site mixing
            // model (0: simple mixing)
            //
      nlPh, /// TKinMet, TSorpMod: number of linked phases (cf. PlPhl, lPh),
            /// default 0.
      nlPc, /// TKinMet, TSorpMod: number of parameters per linked phase,
            /// default 0.
      ndqf, // TSolMod new: number of DQF parameter coefficients per end member,
            // default 3.
      nrcp, // not used TSolMod new: number of reciprocal parameter coefficients
            // per end member, default 3.
      ncsolv, /// TW new: number of solvent parameter coefficients (columns in
              /// solvc array)
      nsolv, /// TW new: number of solvent interaction parameters (rows in solvc
             /// array)
      ncdiel, /// TW new: number of dielectric constant coefficients (colums in
              /// dielc array)
      ndiel, /// TW new: number of dielectric constant parameters (rows in dielc
             /// array)
      ndh,   /// TW new: number of generic DH coefficients (rows in dhc array)

      // TKinMet stuff
      nPRk,  /// number of parallel reactions that affect amount constraints for
             /// k-th phase (1, 2, 3, ...), 1 by default
      nSkr,  /// number of (aqueous or gaseous or surface) species from other
             /// reacting phases involved, 0 by default
      nrpC,  /// number of parameter (coefficients) involved in 'parallel
             /// reaction' terms (0 or 14)
      naptC, /// number of parameter (coefficients) per species involved in
             /// 'activity product' terms (0 or 1)
      nAscC, /// number of parameter coefficients in specific surface area
             /// correction equation ( 0 or 4 )

      numpC, /// number of uptake model parameter coefficients (per end member)

      nFaces, /// number of (separately considered) crystal faces or surface
              /// patches ( 1 to 4 ) compare with NsuT, not the same as nSiT

      // TSorpMod stuff EIL model
      nEIl, // new: number of electrostatic model layers (default: 0, maximum 5)
      nEIp, // new: number of electrostatic model parameters (per layer, default
            // 1, max 4)
      nCDc, // new: number of charge distribution coefficients per surface
            // species (default 0 or max DMCDC = 4)
      Res3, // new: Switch for updating sorption parameters from this phase in
            // BCC
      // if phase is used in SysEq: 1 yes, 0 no; default 0
      // TSorpMod stuff non-EIL model
      nIsoC, // new: number of isotherm parameter coefficients per surface
             // species DC (default 0)
      nIsoS, // new: number of isotherm parameter coefficients per surface site
             // (default 0)
      mDe,  // new: maximum denticity number for surface species (default 1, max
            // 4)
      nSiT, /// new: total number of surface site types in this phase (1 to 8)
      reserv;

  short *ipxt, // Table of indexation for interaction parameters [ncpN][npxM]
               // takes over from PXres

      *ocPRk,  /// KinMet: Operation codes for kinetic 'parallel reaction'
               /// affinity terms [nPRk*2], default 0
      *ixsolv, /// new TW: array of indexes of solvent interaction parameters
               /// [nsolv*2]
      *ixdiel  /// new TW: array of indexes of dielectric interaction parameters
               /// [ndiel*2]
      ;

  float Asur, // Specific surface area of (carrier) phase, m2/g (new: of this
              // tile) default: 0.
      Sigma0, // Standard mean surface energy of solid-aqueous interface, J/m2
      SigmaG, // Standard mean surface energy of gas-aqueous interface, J/m2
      R0p,    // Mean radius r0 for (spherical or cylindrical) particles, nm
      h0p,    // Mean shape factor for (spherical or cylindrical) particles or
              // pores, nm
      Eps,    // Dielectric constant for solid carrier at Tr (reserved)
      Cond,   // Specific conductivity at Tr, Sm/m/cm2 (reserved)
      Rsp1,   // Default maximum surface density, 1/nm2 (reserved)

      Vpor,  // new: Specific pore volume of (carrier) phase, m3/g (default: 0)
             // unused
      fSAs,  // new: fraction of surface area of the sorbent (ref. in lPh)
             // occupied by this surface tile (def. 1)  unused
      fPV,   // new: fraction of phase pore volume occupied by this Donnan
             // electrolyte (default 1)  unused
      MsorI, // new: MSorbent (in g), implicit mass of the sorbent in this site
             // balance based sorption phase (recomputed in GEMS3K from total
             // amounts of sites)

      psdC,  // new: permanent surface charge density (eq/m2), default: 0 unused
      pvdC,  // new: permanent Donnan volume charge density (eq/m3), default: 0
             // unused
      IEC,   // new: ion exchange capacity (eq/kg), default: 0 unused
      fRes2, // new: reserved

      // TSolMod stuff
      *pnc,   // Array of phase-related coefficients of non-ideality model
              // [ncpN][ncpM]
      *scoef, // Array of DC-related coefficients of non-ideality
              // model[nDC][nscM]

      *lPhc, /// TsolMod, TKinMet, TSorpMod: array of phase link parameters
             /// [nlPh*nlPc]
      // new: TSolMod stuff
      *DQFc, // new: array of DQF parameters for DCs in phases [nDC*ndqf]
      *rcpc, // new: array of reciprocal parameters for DCs in phases [nDC*nrcp]
      *solvc, /// TW new: array of solvent interaction parameters [ncsolv*nsolv]
      *dielc, /// TW new: array of dielectric constant parameters [ncdiel*ndiel]
      *dhc,   /// TW new: array of generic DH parameters [ndh]

      // new: TSorpMod stuff
      *EIpc; // new: Array of electrostatic model parameter coefficients per EI
             // layer per surface type [NsuT][nEIl][nEIp] (reserved for
             // TSorpMod)

  float *IsoP, // new: array of isotherm parameter coefficients per surface
               // species [nDC][nIsoC] (reserved for TSorpMod)
      *IsoS,   // new: array of isotherm parameter coefficients per surface site
               // [nSiT][nIsoS] here site density etc. (reserved for TSorpMod)

      // TKinMet stuff
      *feSAr, /// fractions of surface area of the solid related to different
              /// parallel reactions [nPRk]
      *rpCon, /// array of kinetic rate constants for particle faces or
              /// 'parallel reactions' [nPRk][nrpC]
      *apCon, /// array of parameters per species involved in 'activity product'
              /// terms [nSkr] [nPRk][naptC]
      *Ascp,  /// parameter coefficients of equation for corrections of specific
              /// surface area [nAscC]

      *umpCon /// array of uptake model parameters [nDC][numpC] (only SS phases)
      // new:new: array of nucleation model parameters (A.Testino?)
      ;

  // Old sorption model stuff - used so far, before TSolMod is implemented
  // Data in NsuT rows for NsuT surface types (patches)
  // Tier 1: input data per surface site type
  char (*SCMC)[NSCMC];   /// Class of EIL model [i][0] { 4 3 T S D C E I U N };
                         /// Common isotherm (SACT) codes [i][1] for surface
                         /// types|patches ( L C Q 1 2 3 4 F R P f B W S N I )
                         /// [MNST=4][2]
  float (*MASDT)[NMSDT]; /// Area fraction of surface type and other surface
                         /// type parameters [MNST=4][NMSDT=4] [i][0] Reactive
                         /// fraction of surface type in sorbent surface area;
                         /// [i][1] Tournassat parameter A1 for clay edge_
                         /// [i][2] Tournassat parameter A2 for clay edge_
                         /// [i][3] Tournassat parameter A3 for clay edge
  float (*CapT)
      [NCAZP]; /// EIL capacitance densities & f_zeta [MNST=4][NCAZP=4]
               /// [i][0] C1 - inner EIL capacitance density parameter, F/m2
               ///   (TLM, 3LM, BSM, CCM) default 1.0
               /// [i][1] C2 - outer EIL capacitance density, F/m2
               ///   (TLM, 3LM, 4LM) default 0.2
               /// [i][2] C3 - outer EIL capacitance density, F/m2 (4LM),
               /// def.0.2 [i][3] f_zeta - location parameter for slip plane for
               /// zeta potential, fraction of Debye length (default 0.5)

  float (*XfIEC)[NCIEC]; // Constant charge density or IEC on 0-plane on surface
                         // type, 1/nm2 and capacity in eq/kg [MNST=4[NCIEC=2]

  // Tier 2: input data per surface site type
  // Data in nSiT rows for surface site types from 0 to 7, all surf species
  // related to given site(s) must link to the same surface type (patch)
  float (*FsiT)[NFSIT]; /// [nSiT=8][NFSIT]
                        /// | Density of sites of this site type, 1/nm2
                        /// | Capacity of sites of this type, mol/(kg sorbent)
                        /// | Index of surface type owning this site type
                        /// | Reserved input property of this site type

  // Tier 3: input data per surface phase DCs (species)
  // Data for surface species (protolysis, surf complexes, exchange ions)
  char (*XSMD)[NSURFSITE]; /// SCM Modernization: denticity allocation of
                           /// surface species (per row) to up to 8 surface site
                           /// types (number of bonds 1 2 3 4 or 0 if no binding
                           /// to a given site type) [nDC][NSURFSITE=8]

  char (*SATC)[MNCAS]; /// SACT method codes & allocations of individual surface
                       /// species [nDC][MNCAS=4] [0] Allocation index of
                       /// surface species to surface type (patch) { 0 1 2 3 4 5
                       /// max } [1] Surface species: individual SACT code { L Q
                       /// 1 2 3 4 F R N I } [2] Allocation of surface species
                       /// to sorbent (or its end-members) { I V 0 1 2 3 4 5 }
                       /// [3] Units in which surface density is given in MaSDj
                       /// { n } ( {  m M g } reserved ) ",
  float (
      *MASDJ)[DNFCN]; /// Max. density, CD-music and isotherm params
                      /// [nDC][DNFCN=4] Parameters for surface activity
                      /// coefficent terms SACT: | [j][0] Surface species
                      /// complete coverage density (1/nm2)_ | [j][1] SACT
                      /// isotherm parameter 1 (interaction parameter alpha in
                      /// Frumkin (FFG), <0 repulsion, >0 attraction)_ | [j][2]
                      /// SACT isotherm parameter 2 (e.g. QCA, BET SACT)_ |
                      /// [j][3] SACT isotherm parameter 3, e.g. b in BET SACT
#define MaSdj MASDJ

  float (*mCDc)[DMCDC]; /// new: Array of per-formula charges of surface
                        /// species: [0] A (0) plane charge; [1] B (1) plane
                        /// charge; [2] C (2) plane charge; [3] charge balance
                        /// for this species [nDC][DMCDC]

  // DC list
  char (*SM)[DC_RKLEN];  // List of DC record keys included into this phase[nDC]
                         // new stuff (TKinMet, TSorpMod)
  char (*lPh)[PH_RKLEN]; /// TKinMet, TSorpMod: list of record keys of linked
                         /// phases [nlPh] in MULTI vector of phase indexes long
                         /// int *xlPh
  char (*lDCr)[DC_RKLEN];  /// TKinMet: list of record keys (names?) of aq, gas
                           /// or surface catalyzing or inhibiting species for
                           /// parallel reactions [nSkr] to take into MULTI
                           /// vector of DC indexes  long int *xSkr
  char (*lICu)[MAXICNAME]; /// TKinMet: list of IC (elements) names [nDC] each
                           /// representing SS end member in fractionation
                           /// coeffs. to take into MULTI vector of IC indexes
                           /// long int *xICu
  //
  char (
      *dcpcl)[MAXDCNAME]; // new: DC parameter coefficients comment list [nscM]
  char (*ipicl)[MAXDCNAME]; // new: interaction parameter indexes comment list
                            // [ncpN]
  char (*ipccl)[MAXDCNAME]; // new: interaction parameter coefficients comment
                            // list [ncpM]
                            //
  char (*rpkcl)[MAXDCNAME]; /// kinetic rate constants comment list [nrpC]
  char (*rprcl)[MAXDCNAME]; /// kinetic parallel reactions comment list [nPRk]
  char (*umpcl)[MAXDCNAME]; /// uptake kinetic model parameters comment list
                            /// [numpC]
  //
  char (*smcDsl)[MAXDCNAME]; // Tier 3 DC SATC column comment list [MNCAS]
  char (*smcDl)[MAXDCNAME];  // Tier 3 sorption/CD model parameters comment list
                             // per DC column [DMCDC+DNFCN=8] or [nIsoC]
  char (*smcSl)[MAXDCNAME];  // Tier 2 name comments for sorption site types
                             // [NSURFSITE=8]
  char (*smcSpl)[MAXDCNAME]; // new: Tier 2 sorption site parameter comment list
                             // [NFSIT]

  char (*eimPl)[MAXDCNAME]; // Tier 1 surface type parameters comment list
                            // [NSCMC+NMSDT+NCAZP+NCIEC=12] or [DMCDC]
  char (*eimLl)[MAXDCNAME]; // Tier 1 surface types / EIL layer comment list
                            // [MNST=4] or [nEIp]
                            //
  char *DCC, // DC classes { TESKWL GVCHNI JMFD QPR <0-9>  AB  XYZ O } [nDC]
      *DCS,  // Source of input data for DC { r d } d-DCOMP r-REACT    [nDC]
      *lDCd, /// TKinMet: Source of input data for DC { r d } d-DCOMP r-REACT in
             /// lDCr [nSkr]
      *pEq,  // Text with script of IPN equations related to the whole phase
             // (IIPN syntax)
      *dEq,  // Text with script of IPN equations related to phase components
             // (IIPN syntax)
      *tprn, // internal
             // TSorpMod, TKinMet stuff
      *lPhC, /// TSolMod, TKinMet: Phase linkage type codes [nlPh] { 0 1 2 3 ...
             /// }
      *IsoC // new: isotherm/SATC code for this surface site type 2*[nSiT] { L Q
            // M F B ... }
      ;
  char (*sdref)[V_SD_RKLEN]; // List of Data Sources SDref keys
  char (*sdval)[V_SD_VALEN]; // Comments to Data Sources
  // ---------------------------------------------------------------------------------------
  // Work data (SIT, Pitzer, EUNIQUAC, ...)
  char (*lsCat)[MAXDCNAME]; // work object - vector of names of cations
  char (*lsAn)[MAXDCNAME];  // work object - vector of names of anions
  char (*lsNs)[MAXDCNAME];  // work object - names of neutral species except H2O
  short nCat,               // number of cations
      nAn,                  // number of anions
      nNs,    // number of neutral species with  water // BugFix SD 26/11/2010
      *nxCat, // Vector of indexes for cations
      *nxAn,  // vector of indexes for anions
      *nxNs;  // Vector of indexes of neutral species

  // Work data  // Multi-site (sublattice) SS models
  char (*lsMoi)[MAXDCNAME];   // work object - names of moieties (moiety list)
  char (*lsForm)[MAXFORMULA]; // work object - list of chemical formula of DC
                              // [nDC]
  short
      //  nMoi,   // number of moieties
      nSub,    // number of sublattices (site types)
      *nxSub;  // Table of sublattice site indexes [nDC][nMoi]
  float *OcpN; // Table of multiplicity numbers [nDC][nMoi]

} PHASE;

struct elmWindowData;
struct phSetupData;

// Current Phase
class TPhase : public TCModule {
  PHASE ph[1];

protected:
  void CalcPhaseRecord(/*bool getDCC*/);
  void moiety_new(int nDC, int nMoi, bool setDefault);
  void Set_SolMod_Phase_coef();
  void Set_KinMet_Phase_coef();  // new
  void Set_SorpMod_Phase_coef(); // new
  void makeReacDCompListNew(TCStringArray &aDclist, short nDC,
                            char (*SM)[DC_RKLEN], char *DCS);
  void makePhaseListNew(TCStringArray &aPhlist);
  // void makeICompList( const char *caption, TCStringArray& aIclist );
  void DetNumbCatAn(TCStringArray &aDclist);
  void LoadDCC();
  void ensureSorptionCommentLists();
  void set_def_comments(bool clearall, const char *old_sol,
                        const char *old_kin);

public:
  static TPhase *pm;

  PHASE *php;

  TPhase(uint nrt);

  const char *GetName() const override { return "Phase"; }

  void ods_link(int i = 0) override;
  void dyn_set(int i = 0) override;
  void dyn_kill(int i = 0) override;
  void dyn_new(int i = 0) override;
  void set_def(int i = 0) override;

  //  bool check_input( const char *key, int level=1 );

  void RecInput(const char *key) override;
  void MakeQuery() override;
  int RecBuild(const char *key, int mode = VF_UNDEF) override;
  void RecCalc(const char *key) override;
  void RecordPrint(
      const char *key = nullptr) override; // test  phase-sublattice-compress

  // void CmHelp();
  const char *GetHtml() override;
  // added by KD on 21.11.04 for SIT
  void MakeCatAnLists(bool WorkCount, bool WorkAlloc, bool FillOut);
  // make new aq and/or gas phases (re-written by KD 30.07.03)
  void newAqGasPhase(const std::string &akey, const std::string &gkey, int file,
                     const char amod, const char gmod,
                     float apar[4], /*float gpar[4],*/
                     bool useLst = false, TCStringArray lst = {});
  // Added by KD on 31.07.03
  void AssemblePhase(const std::string &key, const char *part, float *param,
                     int file, bool useLst = false, TCStringArray lst = {},
                     int Npar = 4);

  void CopyRecords(const char *prfName, TCStringArray &aPHnoused,
                   TCStringArray &aPHtmp, elmWindowData el_data,
                   phSetupData st_data, std::set<std::string> &SDlist);
  bool CompressRecord(int nDCused, TCIntArray &DCused,
                      const TCStringArray &sys_form_array = {},
                      bool onlyIPX = false);
  void MakeSublatticeLists(const TCStringArray &form_array);

protected:
  int CompressDecomp(int nDCused, const TCIntArray &DCused);
  int CompressSublattice(const TCStringArray &form_array);
  TCStringArray getSavedLsMoi() const;
  TCStringArray readFormulaes(const TCIntArray &DCused) const;
  void CheckNameCatAn(std::string &name, short &nCat, short &nAn, short &nNs);
};

enum ph_affin_term_op_codes { /// TKinMet: codes to control affinity terms
  ATOP_CLASSIC = 0,           /// classic TST affinity term (see
                              /// .../Doc/Descriptions/KinetParams.pdf)
  ATOP_CLASSIC_REV = 1,       /// classic TST affinity term, reversed
  ATOP_SCHOTT = 2,            /// Schott et al. 2012 fig. 1e
  ATOP_HELLMANN = 3,          /// Hellmann Tisserand 2006 eq 9
  ATOP_TENG1 = 4,             /// Teng et al. 2000, eq 13
  ATOP_TENG2 = 5,             /// Teng et al. 2000, Fig 6
  ATOP_FRITZ = 6              /// Fritz et al. 2009, eq 6 nucleation and growth

};

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
// - - - - - - - - - -
#endif //  _m_phase_h
