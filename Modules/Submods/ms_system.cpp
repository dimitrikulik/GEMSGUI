//-------------------------------------------------------------------
// $Id: ms_system.cpp 1391 2009-08-10 12:58:16Z gems $
//
// Implementation of TSyst class, config, load and pack functions
//
// Rewritten from C to C++ by S.Dmytriyeva
// Copyright (C) 1995-2012 S.Dmytriyeva, D.Kulik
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

#include "GEMS3K/m_const_base.h"
#include "m_syseq.h"
#include "visor.h"

const char A_EMPTY = '`';

const char *TSyst::GetHtml() { return GSM_SYSTEM_HTML; }

TSyst *TSyst::sm;

TSyst::TSyst(int nrt) : TCModule(nrt) { set_def(); }

void TSyst::EvPageChanged(int nPage) {
  if (sy.N == 0)
    return; // no Equstat load
  switch (nPage) {
  case 3:
    ICompExit();
    break;
  case 2:
    PhaseExit();
    break;
  case 1:
    DCompExit();
    break;
  }
}

void TSyst::CellChanged(bool val) {
  TSysEq::pm->CellChanged(val);
  TCModule::CellChanged(val);
}

// link values to objects
void TSyst::ods_link(int /*q*/) {
  RMULTS *mup = TRMults::sm->GetMU();
  // aObj[ o_symus]->SetPtr( sy.mus );
  // aObj[ o_sypot]->SetPtr( sy.pot );
  // aObj[ o_sysymb]->SetPtr(  sy.symb );
  // aObj[ o_sytime]->SetPtr(  sy.time_ );
  // aObj[ o_sywhat]->SetPtr(  sy.what );
  // aObj[ o_syphst]->SetPtr(  sy.PhmKey );       !!!!!! Check DOD
  // aObj[ o_syname]->SetPtr(  sy.name );
  // aObj[ o_synotes]->SetPtr( sy.notes );
  aObj[o_sypmod]->SetPtr(&sy.PE);   /*a 10*/
  aObj[o_sypvec]->SetPtr(&sy.PbIC); /*a 28*/
  aObj[o_syn]->SetPtr(&sy.N);
  aObj[o_syl]->SetPtr(&sy.L);             /*i 6*/
  aObj[o_syfi]->SetPtr(&sy.Fi);           /*i 4*/
  aObj[o_sylbc]->SetPtr(&sy.La);          /*i 4*/
  aObj[o_sylns]->SetPtr(&sy.LO);          /*i 7*/
  aObj[o_sypmm]->SetPtr(&sy.Pmin);        /*f 3*/
  aObj[o_sytmm]->SetPtr(&sy.Tmin);        /*f 3*/
  aObj[o_sytdev]->SetPtr(&sy.Tdev1);      /*f 2*/
  aObj[o_symsolids]->SetPtr(&sy.Msolids); /*f 1*/
  aObj[o_symass]->SetPtr(&sy.Mbel);       /*f 6*/
  aObj[o_syvol]->SetPtr(&sy.Vsys);        /*f 2*/
  aObj[o_syproc]->SetPtr(&sy.Time);       /*f 3*/
  aObj[o_syl1]->SetPtr(sy.Ll);
  aObj[o_syl1]->SetDim(mup->Fi, 1);
  aObj[o_syrlc]->SetPtr(sy.RLC);
  aObj[o_syrlc]->SetDim(mup->L, 1);
  aObj[o_syrsc]->SetPtr(sy.RSC);
  aObj[o_syrsc]->SetDim(mup->L, 1);
  aObj[o_syrflc]->SetPtr(sy.RFLC);
  aObj[o_syrflc]->SetDim(mup->Fi, 1);
  aObj[o_syrfsc]->SetPtr(sy.RFSC);
  aObj[o_syrfsc]->SetDim(mup->Fi, 1);
  aObj[o_syicl]->SetPtr(sy.Icl);
  aObj[o_syicl]->SetDim(mup->N, 1);
  aObj[o_sydcl]->SetPtr(sy.Dcl);
  aObj[o_sydcl]->SetDim(mup->L, 1);
  aObj[o_sypcl]->SetPtr(sy.Pcl);
  aObj[o_sypcl]->SetDim(mup->Fi, 1);
  aObj[o_syacl]->SetPtr(sy.Acl);
  aObj[o_syacl]->SetDim(mup->La, 1);
  aObj[o_sybiun]->SetPtr(sy.BIun);
  aObj[o_sybiun]->SetDim(mup->N, 1);
  aObj[o_syxdun]->SetPtr(sy.XDun);
  aObj[o_syxdun]->SetDim(mup->L, 1);
  aObj[o_syxaun]->SetPtr(sy.XAun);
  aObj[o_syxaun]->SetDim(mup->La, 1);
  aObj[o_syxpun]->SetPtr(sy.XPun);
  aObj[o_syxpun]->SetDim(mup->Fi, 1);
  aObj[o_syb]->SetPtr(sy.B);
  aObj[o_syb]->SetDim(mup->N, 1);
  aObj[o_sydelb]->SetPtr(sy.delB);
  aObj[o_sydelb]->SetDim(mup->N, 1);
  aObj[o_sybi]->SetPtr(sy.BI);
  aObj[o_sybi]->SetDim(mup->N, 1);
  aObj[o_syxea]->SetPtr(sy.XeA);
  aObj[o_syxea]->SetDim(mup->La, 1);
  aObj[o_syxed]->SetPtr(sy.XeD);
  aObj[o_syxed]->SetDim(mup->L, 1);
  aObj[o_syphm]->SetPtr(sy.Phm);
  aObj[o_syphm]->SetDim(mup->Fi, 1);
  aObj[o_sypparc]->SetPtr(sy.Pparc);
  aObj[o_sypparc]->SetDim(mup->L, 1);
  aObj[o_sysatc]->SetPtr(sy.SATC);
  aObj[o_sysatc]->SetDim(mup->Lads, MNCAS); // Modified: MNCAS=4
  //    aObj[ o_sysatc]->SetDim( mup->Ls, 2 );

  aObj[o_sydul]->SetPtr(sy.DUL);
  aObj[o_sydul]->SetDim(mup->L, 1);
  aObj[o_sydll]->SetPtr(sy.DLL);
  aObj[o_sydll]->SetDim(mup->L, 1);
  aObj[o_sygex]->SetPtr(sy.GEX);
  aObj[o_sygex]->SetDim(mup->L, 1);
  aObj[o_sypul]->SetPtr(sy.PUL);
  aObj[o_sypul]->SetDim(mup->Fi, 1);
  aObj[o_sypll]->SetPtr(sy.PLL);
  aObj[o_sypll]->SetDim(mup->Fi, 1);
  aObj[o_syyof]->SetPtr(sy.YOF);
  aObj[o_syyof]->SetDim(mup->Fi, 1);
  aObj[o_sylngmf]->SetPtr(sy.lnGmf);
  aObj[o_sylngmf]->SetDim(mup->L, 1);
  // SCM Modernization: Group 3 Surface species DC parameters
  aObj[o_symasdj]->SetPtr(sy.MASDJ);
  aObj[o_symasdj]->SetDim(mup->Lads, DNFCN); // SCM Modernization: DNFCN=4
  aObj[o_syxsmd]->SetPtr(sy.XSMD);
  aObj[o_syxsmd]->SetDim(mup->Lads, NSURFSITES);
  aObj[o_symcdc]->SetPtr(sy.mCDc);
  aObj[o_symcdc]->SetDim(mup->Lads, DMCDC); // SCM Modernization: DMCDC=4
  aObj[o_syaalp]->SetPtr(sy.Aalp);
  aObj[o_syaalp]->SetDim(mup->Fi, 1);
  aObj[o_sysigm]->SetPtr(sy.Sigm);
  aObj[o_sysigm]->SetDim(mup->Fi, 2);
  aObj[o_syxr0h0]->SetPtr(sy.Xr0h0);
  aObj[o_syxr0h0]->SetDim(mup->Fi, 2);
  aObj[o_syxeps]->SetPtr(sy.XEpsC);
  aObj[o_syxeps]->SetDim(mup->Fi, 2);
  // SCM Modernization: Group 2 Surface site types
  // [mu.Fia][NSURFSITES=8][NFSIT=4]
  aObj[o_synfsp]->SetPtr(sy.Nfsp);
  aObj[o_synfsp]->SetDim(mup->Fia, NSURFSITES * NFSIT);
  // SCM Modernization: Group 1 Surface types / domains
  // [mu.Fia][MNST=4][NMSDT=4]
  aObj[o_symasdt]->SetPtr(sy.MASDT);
  aObj[o_symasdt]->SetDim(mup->Fia, MNST * NMSDT);
  // SCM Modernization: EIL capacitance densities and slip plane parameter
  // (split per column transpose from Phase CapT)
  aObj[o_syxcapa]->SetPtr(
      sy.XcapA); // C1 inner capacitance density (TLM,CCM,BSM,3LM,4LM)
  aObj[o_syxcapa]->SetDim(mup->Fia, MNST);
  aObj[o_syxcapb]->SetPtr(
      sy.XcapB); // C2 outer capacitance density (TLM,3LM,4LM)
  aObj[o_syxcapb]->SetDim(mup->Fia, MNST);
  aObj[o_syxcapc]->SetPtr(sy.XcapC); // C3 4LM capacitance density
  aObj[o_syxcapc]->SetDim(mup->Fia, MNST);
  aObj[o_syxcapf]->SetPtr(
      sy.XcapZ); // f_zeta electrokinetic slip plane parameter
  aObj[o_syxcapf]->SetDim(mup->Fia, MNST);
  aObj[o_syxfiec]->SetPtr(sy.XfIEC);
  aObj[o_syxfiec]->SetDim(
      mup->Fia, MNST * NCIEC); // SCM Modernization: [mu.Fia][MNST=4][NCIEC=2]
  aObj[o_syscmt]->SetPtr(sy.SCMC);
  aObj[o_syscmt]->SetDim(
      mup->Fia, MNST * NSCMC); // SCM Modernization: [mu.Fia][MNST=4][NSCMC=2]
  aObj[o_syxlam]->SetPtr(sy.Xlam);
  aObj[o_syxlam]->SetDim(mup->Fia, MNST);

  aObj[o_syguns]->SetPtr(sy.Guns);
  aObj[o_syguns]->SetDim(mup->L, 1);
  aObj[o_syvuns]->SetPtr(sy.Vuns);
  aObj[o_syvuns]->SetDim(mup->L, 1);
}

// set dynamic Objects ptr to values
void TSyst::dyn_set(int /*q*/) {
  sy.Ll = (short *)aObj[o_syl1]->GetPtr();
  sy.RLC = (char *)aObj[o_syrlc]->GetPtr();
  sy.RSC = (char *)aObj[o_syrsc]->GetPtr();
  sy.RFLC = (char *)aObj[o_syrflc]->GetPtr();
  sy.RFSC = (char *)aObj[o_syrfsc]->GetPtr();
  sy.Icl = (char *)aObj[o_syicl]->GetPtr();
  sy.Dcl = (char *)aObj[o_sydcl]->GetPtr();
  sy.Pcl = (char *)aObj[o_sypcl]->GetPtr();
  sy.Acl = (char *)aObj[o_syacl]->GetPtr();
  sy.BIun = (char *)aObj[o_sybiun]->GetPtr();
  sy.XDun = (char *)aObj[o_syxdun]->GetPtr();
  sy.XAun = (char *)aObj[o_syxaun]->GetPtr();
  sy.XPun = (char *)aObj[o_syxpun]->GetPtr();
  sy.B = (double *)aObj[o_syb]->GetPtr();
  sy.delB = (double *)aObj[o_sydelb]->GetPtr();
  sy.BI = (double *)aObj[o_sybi]->GetPtr();
  sy.XeA = (double *)aObj[o_syxea]->GetPtr();
  sy.XeD = (double *)aObj[o_syxed]->GetPtr();
  sy.Phm = (double *)aObj[o_syphm]->GetPtr();

  sy.Pparc = (double *)aObj[o_sypparc]->GetPtr();
  sy.SATC = (char (*)[MNCAS])aObj[o_sysatc]->GetPtr(); // Modified: MNCAS=4

  sy.DUL = (double *)aObj[o_sydul]->GetPtr();
  sy.DLL = (double *)aObj[o_sydll]->GetPtr();
  sy.GEX = (double *)aObj[o_sygex]->GetPtr();
  sy.PUL = (double *)aObj[o_sypul]->GetPtr();
  sy.PLL = (double *)aObj[o_sypll]->GetPtr();
  sy.YOF = (double *)aObj[o_syyof]->GetPtr();
  sy.lnGmf = (double *)aObj[o_sylngmf]->GetPtr();
  sy.MASDJ =
      (float (*)[DNFCN])aObj[o_symasdj]->GetPtr(); // SCM Modernization: DNFCN=4
  sy.XSMD =
      (char (*)[NSURFSITES])aObj[o_syxsmd]->GetPtr(); // Modified: NSURFSITES=8
  sy.mCDc =
      (float (*)[DMCDC])aObj[o_symcdc]->GetPtr(); // SCM Modernization: DMCDC=4
  sy.Aalp = (double *)aObj[o_syaalp]->GetPtr();
  sy.Sigm = (double (*)[2])aObj[o_sysigm]->GetPtr();
  sy.Xr0h0 = (double (*)[2])aObj[o_syxr0h0]->GetPtr();
  sy.XEpsC = (double (*)[2])aObj[o_syxeps]->GetPtr();
  sy.Nfsp =
      (float (*)[NSURFSITES][NFSIT])aObj[o_synfsp]
          ->GetPtr(); // SCM Modernization: [mu.Fia][NSURFSITES=8][NFSIT=4]
  sy.MASDT = (float (*)[MNST][NMSDT])aObj[o_symasdt]
                 ->GetPtr(); // SCM Modernization: [mu.Fia][MNST=4][NMSDT=4]
  sy.XcapA = (float (*)[MNST])aObj[o_syxcapa]
                 ->GetPtr(); // SCM Modernization: [mu.Fia][MNST=4]
  sy.XcapB = (float (*)[MNST])aObj[o_syxcapb]->GetPtr();
  sy.XcapC =
      (float (*)[MNST])aObj[o_syxcapc]->GetPtr(); // C3 4LM capacitance density
  sy.XcapZ =
      (float (*)[MNST])aObj[o_syxcapf]->GetPtr(); // f_zeta slip plane parameter
  sy.XfIEC = (float (*)[MNST][NCIEC])aObj[o_syxfiec]
                 ->GetPtr(); // SCM Modernization: [mu.Fia][MNST=4][NCIEC=2]
  sy.SCMC = (char (*)[MNST][NSCMC])aObj[o_syscmt]
                ->GetPtr(); // SCM Modernization: [mu.Fia][MNST=4][NSCMC=2]
  sy.Xlam = (float (*)[MNST])aObj[o_syxlam]->GetPtr();

  sy.Guns = (double *)aObj[o_syguns]->GetPtr();
  sy.Vuns = (double *)aObj[o_syvuns]->GetPtr();
}

// free dynamic memory in objects and values
void TSyst::dyn_kill(int /*q*/) {
  sy.Ll = (short *)aObj[o_syl1]->Free();
  sy.RLC = (char *)aObj[o_syrlc]->Free();
  sy.RSC = (char *)aObj[o_syrsc]->Free();
  sy.RFLC = (char *)aObj[o_syrflc]->Free();
  sy.RFSC = (char *)aObj[o_syrfsc]->Free();
  sy.Icl = (char *)aObj[o_syicl]->Free();
  sy.Dcl = (char *)aObj[o_sydcl]->Free();
  sy.Pcl = (char *)aObj[o_sypcl]->Free();
  sy.Acl = (char *)aObj[o_syacl]->Free();
  sy.BIun = (char *)aObj[o_sybiun]->Free();
  sy.XDun = (char *)aObj[o_syxdun]->Free();
  sy.XAun = (char *)aObj[o_syxaun]->Free();
  sy.XPun = (char *)aObj[o_syxpun]->Free();
  sy.B = (double *)aObj[o_syb]->Free();
  sy.delB = (double *)aObj[o_sydelb]->Free();
  sy.BI = (double *)aObj[o_sybi]->Free();
  sy.XeA = (double *)aObj[o_syxea]->Free();
  sy.XeD = (double *)aObj[o_syxed]->Free();
  sy.Phm = (double *)aObj[o_syphm]->Free();
  sy.Pparc = (double *)aObj[o_sypparc]->Free();
  sy.SATC = (char (*)[MNCAS])aObj[o_sysatc]->Free(); // Modified: MNCAS=4

  sy.DUL = (double *)aObj[o_sydul]->Free();
  sy.DLL = (double *)aObj[o_sydll]->Free();
  sy.GEX = (double *)aObj[o_sygex]->Free();
  sy.PUL = (double *)aObj[o_sypul]->Free();
  sy.PLL = (double *)aObj[o_sypll]->Free();
  sy.YOF = (double *)aObj[o_syyof]->Free();
  sy.lnGmf = (double *)aObj[o_sylngmf]->Free();
  sy.MASDJ =
      (float (*)[DNFCN])aObj[o_symasdj]->Free(); // SCM Modernization: DNFCN=4
  sy.XSMD = (char (*)[NSURFSITES])aObj[o_syxsmd]->Free(); // Modified:
  sy.mCDc =
      (float (*)[DMCDC])aObj[o_symcdc]->Free(); // SCM Modernization: DMCDC=4
  sy.Aalp = (double *)aObj[o_syaalp]->Free();
  sy.Sigm = (double (*)[2])aObj[o_sysigm]->Free();
  sy.Xr0h0 = (double (*)[2])aObj[o_syxr0h0]->Free();
  sy.XEpsC = (double (*)[2])aObj[o_syxeps]->Free();
  sy.Nfsp = (float (*)[NSURFSITES][NFSIT])aObj[o_synfsp]
                ->Free(); // SCM Modernization: [mu.Fia][NSURFSITES=8][NFSIT=4]
  sy.MASDT = (float (*)[MNST][NMSDT])aObj[o_symasdt]
                 ->Free(); // SCM Modernization: [mu.Fia][MNST=4][NMSDT=4]
  sy.XcapA = (float (*)[MNST])aObj[o_syxcapa]
                 ->Free(); // SCM Modernization: [mu.Fia][MNST=4]
  sy.XcapB = (float (*)[MNST])aObj[o_syxcapb]->Free();
  sy.XcapC =
      (float (*)[MNST])aObj[o_syxcapc]->Free(); // C3 4LM capacitance density
  sy.XcapZ =
      (float (*)[MNST])aObj[o_syxcapf]->Free(); // f_zeta slip plane parameter
  sy.XfIEC = (float (*)[MNST][NCIEC])aObj[o_syxfiec]
                 ->Free(); // SCM Modernization: [mu.Fia][MNST=4][NCIEC=2]
  sy.SCMC = (char (*)[MNST][NSCMC])aObj[o_syscmt]
                ->Free(); // SCM Modernization: [mu.Fia][MNST=4][NSCMC=2]
  sy.Xlam = (float (*)[MNST])aObj[o_syxlam]->Free();

  sy.Guns = (double *)aObj[o_syguns]->Free();
  sy.Vuns = (double *)aObj[o_syvuns]->Free();
}

// realloc dynamic memory
void TSyst::dyn_new(int /*q*/) {
  RMULTS *mup = TRMults::sm->GetMU();
  ErrorIf(mup->L < 2, GetName(), "mup->L < 2");

  /* Necessary arrays */
  sy.Ll = (short *)aObj[o_syl1]->Alloc(mup->Fi, 1, I_);
  sy.B = (double *)aObj[o_syb]->Alloc(mup->N, 1, D_);
  sy.Icl = (char *)aObj[o_syicl]->Alloc(mup->N, 1, A_);
  sy.Dcl = (char *)aObj[o_sydcl]->Alloc(mup->L, 1, A_);
  sy.Pcl = (char *)aObj[o_sypcl]->Alloc(mup->Fi, 1, A_);
  if (mup->La)
    sy.Acl = (char *)aObj[o_syacl]->Alloc(mup->La, 1, A_);
  else
    sy.Acl = (char *)aObj[o_syacl]->Free();

  // no default arrays
  /* compositions */
  if (sy.PbIC != S_OFF) {
    sy.BI = (double *)aObj[o_sybi]->Alloc(mup->N, 1, D_);
    sy.BIun = (char *)aObj[o_sybiun]->Alloc(mup->N, 1, A_);
  } else {
    sy.BI = (double *)aObj[o_sybi]->Free();
    sy.BIun = (char *)aObj[o_sybiun]->Free();
  }
  if (sy.PbIC != S_OFF && sy.PdelB != S_OFF)
    sy.delB = (double *)aObj[o_sydelb]->Alloc(mup->N, 1, D_);
  else
    sy.delB = (double *)aObj[o_sydelb]->Free();

  if (sy.PbDC != S_OFF) {
    sy.XeD = (double *)aObj[o_syxed]->Alloc(mup->L, 1, D_);
    sy.XDun = (char *)aObj[o_syxdun]->Alloc(mup->L, 1, A_);
  } else {
    sy.XeD = (double *)aObj[o_syxed]->Free();
    sy.XDun = (char *)aObj[o_syxdun]->Free();
  }
  if (sy.PbAC != S_OFF && mup->La > 0) {
    sy.XeA = (double *)aObj[o_syxea]->Alloc(mup->La, 1, D_);
    sy.XAun = (char *)aObj[o_syxaun]->Alloc(mup->La, 1, A_);
  } else {
    sy.XAun = (char *)aObj[o_syxaun]->Free();
    sy.XeA = (double *)aObj[o_syxea]->Free();
  }
  if (sy.PbPH != S_OFF) {
    sy.Phm = (double *)aObj[o_syphm]->Alloc(mup->Fi, 1, D_);
    sy.XPun = (char *)aObj[o_syxpun]->Alloc(mup->Fi, 1, A_);
  } else {
    sy.Phm = (double *)aObj[o_syphm]->Free();
    sy.XPun = (char *)aObj[o_syxpun]->Free();
  }

  /* limits */
  if (sy.DLLim != S_OFF)
    sy.DLL = (double *)aObj[o_sydll]->Alloc(mup->L, 1, D_);
  else
    sy.DLL = (double *)aObj[o_sydll]->Free();

  if (sy.DULim != S_OFF)
    sy.DUL = (double *)aObj[o_sydul]->Alloc(mup->L, 1, D_);
  else
    sy.DUL = (double *)aObj[o_sydul]->Free();

  if (sy.DULim != S_OFF || sy.DLLim != S_OFF) {
    sy.RLC = (char *)aObj[o_syrlc]->Alloc(mup->L, 1, A_);
    sy.RSC = (char *)aObj[o_syrsc]->Alloc(mup->L, 1, A_);
  } else {
    sy.RLC = (char *)aObj[o_syrlc]->Free();
    sy.RSC = (char *)aObj[o_syrsc]->Free();
  }
  if (sy.PLLim != S_OFF)
    sy.PLL = (double *)aObj[o_sypll]->Alloc(mup->Fi, 1, D_);
  else
    sy.PLL = (double *)aObj[o_sypll]->Free();

  if (sy.PULim != S_OFF)
    sy.PUL = (double *)aObj[o_sypul]->Alloc(mup->Fi, 1, D_);
  else
    sy.PUL = (double *)aObj[o_sypul]->Free();

  if (sy.PULim != S_OFF || sy.PLLim != S_OFF) {
    sy.RFLC = (char *)aObj[o_syrflc]->Alloc(mup->Fi, 1, A_);
    sy.RFSC = (char *)aObj[o_syrfsc]->Alloc(mup->Fi, 1, A_);
  } else {
    sy.RFLC = (char *)aObj[o_syrflc]->Free();
    sy.RFSC = (char *)aObj[o_syrfsc]->Free();
  }

  /* add parameters */
  if (sy.PYOF != S_OFF)
    sy.YOF = (double *)aObj[o_syyof]->Alloc(mup->Fi, 1, D_);
  else
    sy.YOF = (double *)aObj[o_syyof]->Free();

  if (sy.PParc != S_OFF)
    sy.Pparc = (double *)aObj[o_sypparc]->Alloc(mup->L, 1, D_);
  else
    sy.Pparc = (double *)aObj[o_sypparc]->Free();

  if (sy.PSATT != S_OFF)
    sy.SATC = (char (*)[MNCAS])aObj[o_sysatc]->Alloc(mup->Lads, MNCAS,
                                                     A_); // Modified: MNCAS=4
  //        sy.SATC = (char (*)[2])aObj[ o_sysatc]->Alloc( mup->Ls, 2, A_ );
  else
    sy.SATC = (char (*)[MNCAS])aObj[o_sysatc]->Free();

  if (sy.PGEX != S_OFF)
    sy.GEX = (double *)aObj[o_sygex]->Alloc(mup->L, 1, D_);
  else
    sy.GEX = (double *)aObj[o_sygex]->Free();

  if (sy.PMaSdj != S_OFF) {
    sy.MASDJ = (float (*)[DNFCN])aObj[o_symasdj]->Alloc(
        mup->Lads, DNFCN, F_); // SCM Modernization: DNFCN=4
    sy.mCDc = (float (*)[DMCDC])aObj[o_symcdc]->Alloc(
        mup->Lads, DMCDC, F_); // SCM Modernization: DMCDC=4
    sy.XSMD =
        (char (*)[NSURFSITES])aObj[o_syxsmd]->Alloc(mup->Lads, NSURFSITES, A_);
    // sy.XSMD = (mup->Lads > 0) ? new char[mup->Lads][NSURFSITE]() : nullptr;
  } else {
    sy.MASDJ = (float (*)[DNFCN])aObj[o_symasdj]->Free();
    sy.mCDc = (float (*)[DMCDC])aObj[o_symcdc]->Free();
    sy.XSMD = (char (*)[NSURFSITES])aObj[o_syxsmd]->Free();
    // if (sy.XSMD) {
    //   delete[] sy.XSMD;
    //   sy.XSMD = nullptr;
    // }
  }

  if (sy.PlnGf != S_OFF)
    sy.lnGmf = (double *)aObj[o_sylngmf]->Alloc(mup->L, 1, D_);
  else
    sy.lnGmf = (double *)aObj[o_sylngmf]->Free();

  /* Params of dispers phase */
  if (sy.PAalp != S_OFF)
    sy.Aalp = (double *)aObj[o_syaalp]->Alloc(mup->Fi, 1, D_);
  else
    sy.Aalp = (double *)aObj[o_syaalp]->Free();

  /* Modifications  */
  if (sy.PSigm != S_OFF)
    sy.Sigm = (double (*)[2])aObj[o_sysigm]->Alloc(mup->Fi, 2, D_);
  else
    sy.Sigm = (double (*)[2])aObj[o_sysigm]->Free();

  if (sy.PXepsC != S_OFF)
    sy.XEpsC = (double (*)[2])aObj[o_syxeps]->Alloc(mup->Fi, 2, D_);
  else
    sy.XEpsC = (double (*)[2])aObj[o_syxeps]->Free();

  if (sy.PXr0h0 != S_OFF)
    sy.Xr0h0 = (double (*)[2])aObj[o_syxr0h0]->Alloc(mup->Fi, 2, D_);
  else
    sy.Xr0h0 = (double (*)[2])aObj[o_syxr0h0]->Free();

  if (sy.PNfsp != S_OFF && sy.NsTm > 0) {
    sy.Nfsp = (float (*)[NSURFSITES][NFSIT])aObj[o_synfsp]->Alloc(
        mup->Fia, NSURFSITES * NFSIT,
        F_); // SCM Modernization: [mu.Fia][NSURFSITES=8][NFSIT=4]
    sy.SCMC = (char (*)[MNST][NSCMC])aObj[o_syscmt]->Alloc(
        mup->Fia, MNST * NSCMC,
        A_); // SCM Modernization: [mu.Fia][MNST=4][NSCMC=2]
  } else {
    sy.Nfsp = (float (*)[NSURFSITES][NFSIT])aObj[o_synfsp]->Free();
    sy.SCMC = (char (*)[MNST][NSCMC])aObj[o_syscmt]->Free();
  }

  if (sy.PMaSdt != S_OFF && sy.NsTm > 0)
    sy.MASDT = (float (*)[MNST][NMSDT])aObj[o_symasdt]->Alloc(
        mup->Fia, MNST * NMSDT,
        F_); // SCM Modernization: [mu.Fia][MNST=4][NMSDT=4]
  else
    sy.MASDT = (float (*)[MNST][NMSDT])aObj[o_symasdt]->Free();

  if (sy.PXcapA != S_OFF && sy.NsTm > 0)
    sy.XcapA = (float (*)[MNST])aObj[o_syxcapa]->Alloc(
        mup->Fia, MNST, F_); // SCM Modernization: [mu.Fia][MNST=4]
  else
    sy.XcapA = (float (*)[MNST])aObj[o_syxcapa]->Free();

  if (sy.PXcapB != S_OFF && sy.NsTm > 0)
    sy.XcapB = (float (*)[MNST])aObj[o_syxcapb]->Alloc(
        mup->Fia, MNST, F_); // SCM Modernization: [mu.Fia][MNST=4]
  else
    sy.XcapB = (float (*)[MNST])aObj[o_syxcapb]->Free();

  // SCM Modernization: EIL C3 (4LM) capacitance density and slip plane f_zeta
  // allocation
  if (sy.PXcapC != S_OFF && sy.NsTm > 0) {
    sy.XcapC = (float (*)[MNST])aObj[o_syxcapc]->Alloc(mup->Fia, MNST, F_);
    sy.XcapZ = (float (*)[MNST])aObj[o_syxcapf]->Alloc(mup->Fia, MNST, F_);
  } else {
    sy.XcapC = (float (*)[MNST])aObj[o_syxcapc]->Free();
    sy.XcapZ = (float (*)[MNST])aObj[o_syxcapf]->Free();
  }

  if (sy.PXfIEC != S_OFF && sy.NsTm > 0)
    sy.XfIEC = (float (*)[MNST][NCIEC])aObj[o_syxfiec]->Alloc(
        mup->Fia, MNST * NCIEC,
        F_); // SCM Modernization: [mu.Fia][MNST=4][NCIEC=2]
  else
    sy.XfIEC = (float (*)[MNST][NCIEC])aObj[o_syxfiec]->Free();

  if (sy.PXlam != S_OFF && sy.NsTm > 0)
    sy.Xlam = (float (*)[MNST])aObj[o_syxlam]->Alloc(mup->Fia, MNST, F_);
  else
    sy.Xlam = (float (*)[MNST])aObj[o_syxlam]->Free();

  sy.Guns = (double *)aObj[o_syguns]->Alloc(mup->L, 1, D_);
  sy.Vuns = (double *)aObj[o_syvuns]->Alloc(mup->L, 1, D_);
}

// set default information
void TSyst::set_def(int /*q*/) {
  // strcpy( sy.name, "`");
  // strcpy( sy.notes, "`");
  // memset( sy.PhmKey, 0, EQ_RKLEN );

  TProfil *aPa = dynamic_cast<TProfil *>(aMod[RT_PARAM].get());
  RMULTS *mup = TRMults::sm->GetMU();

  bool is_a = false;
  bool is_x = false;
  bool is_g = false;
  if (pVisor->ProfileMode)
    for (int i = 0; i < mup->Fi; i++) {
      if (mup->PHC[i] == PH_AQUEL)
        is_a = true;
      if (mup->PHC[i] == PH_SORPTION || mup->PHC[i] == PH_ADSSBEIL ||
          /* mup->PHC[i] == PH_ADSORPT || mup->PHC[i] == PH_IONEX || */
          mup->PHC[i] == PH_POLYEL)
        is_x = true;
      if (mup->PHC[i] == PH_GASMIX || mup->PHC[i] == PH_PLASMA)
        is_g = true;
    }
  else
    is_x = true;
  memcpy(&sy.PE, aPa->pa.SYppc, 10);
  memcpy(&sy.PbIC, aPa->pa.SYpvc, 28);
  if (!is_a && !is_x && !is_g)
    sy.PE = '-';
  if (is_x) {
    sy.PBeq = '+';
    sy.PSATT = '+';
    sy.PMaSdj = '+';
    sy.PNfsp = '+';
    sy.PMaSdt = '+';
    sy.PXcapA = '+';
    sy.PXcapB = '+';
    sy.PXcapC = '+';
    sy.PXfIEC = '+';
    sy.PXlam = '+';
  }
  memset(&sy.N, 0, 22 * sizeof(short));
  memset(&sy.Pmin, 0, 20 * sizeof(float));
  if (is_x)
    sy.NsTm = MNST;

  sy.Ll = 0;
  sy.RLC = 0;
  sy.RSC = 0;
  sy.RFLC = 0;
  sy.RFSC = 0;
  sy.Icl = 0;
  sy.Dcl = 0;
  sy.Pcl = 0;
  sy.Acl = 0;
  sy.BIun = 0;
  sy.XDun = 0;
  sy.XAun = 0;
  sy.XPun = 0;
  sy.B = 0;
  sy.delB = 0;
  sy.BI = 0;
  sy.XeA = 0;
  sy.XeD = 0;
  sy.Phm = 0;
  sy.Pparc = 0;
  sy.SATC = 0;
  sy.DUL = 0;
  sy.DLL = 0;
  sy.GEX = 0;
  sy.PUL = 0;
  sy.PLL = 0;
  sy.YOF = 0;
  sy.lnGmf = 0;
  sy.MASDJ = 0;
  sy.mCDc = 0;
  sy.XSMD = 0;
  sy.Aalp = 0;
  sy.Sigm = 0;
  sy.Xr0h0 = 0;
  sy.XEpsC = 0;
  sy.Nfsp = 0;
  sy.MASDT = 0;
  sy.XcapA = 0;
  sy.XcapB = 0;
  sy.XcapC = 0; // New: C3 4LM capacitance density
  sy.XcapZ = 0; // New: f_zeta slip plane parameter
  sy.XfIEC = 0;
  sy.SCMC = 0;
  sy.Xlam = 0;

  sy.Guns = 0;
  sy.Vuns = 0;

  //  memset ( sy.PhmKey, ' ', EQ_RKLEN-1 );  // Added 27.10.99 DAK
  //   sy.PhmKey[EQ_RKLEN-1] = 0;              //
}

// load data from TSysEq

void TSyst::loadData(bool newRec, int reBuildType) {
  TSysEq *STat = dynamic_cast<TSysEq *>(aMod[RT_SYSEQ].get());
  RMULTS *mup = TRMults::sm->GetMU();

  if (mup->Fia > 0 || STat->ssp->DM[20] > 0) {
    STat->ssp->DM[17] = MNST;
    STat->ssp->switches[28] = S_REM; // PNfsp
    STat->ssp->switches[29] = S_REM; // PMaSdt
    STat->ssp->switches[30] = S_REM; // PXcapC
    STat->ssp->switches[31] = S_REM; // PXcapA
    STat->ssp->switches[32] = S_REM; // PXcapB
    STat->ssp->switches[33] = S_REM; // PXfIEC
    STat->ssp->switches[36] = S_REM; // PXlam
    STat->ssp->switches[19] = S_REM; // PSATT
    STat->ssp->switches[22] = S_REM; // PMaSdj
    STat->ssp->switches[24] = S_REM; // PAalp
    STat->ssp->switches[9] = '+';   // PBeq
  }

  {
    memcpy(&sy.PE, STat->ssp->switches, 38);
    memcpy(&sy.N, STat->ssp->DM, 22 * sizeof(short));
    memcpy(&sy.Pmin, STat->ssp->PPm, 20 * sizeof(float));
    if (mup->Fia > 0 || STat->ssp->DM[20] > 0) {
      sy.NsTm = MNST;
      sy.PNfsp = '+';
      sy.PMaSdt = '+';
      sy.PXcapA = '+';
      sy.PXcapB = '+';
      sy.PXcapC = '+';
      sy.PXfIEC = '+';
      sy.PXlam = '+';
      sy.PSATT = '+';
      sy.PMaSdj = '+';
      sy.PBeq = '+';
    }
    dyn_new();
  }
  if (newRec == false) {
    setDefData();
    if (reBuildType != VF3_1)
      unpackData();
  } else {
    /*TProfil *aPa=(TProfil *)aMod[RT_PARAM];
    for( int i=0; i<mup->N; i++ )
        sy.B[i] = aPa->pa.p.DB*10;  */
    // Sveta 17/05/99  if( !vfQuestion(window(), GetName(), "Retain previous
    // SyStat definition?") )
    if (sy.PbPH != S_OFF && sy.XPun[mup->Fi - 1] != QUAN_GRAM) {
      memset(sy.XPun, QUAN_GRAM, mup->Fi);
      memset(sy.Phm, 0, mup->Fi * sizeof(double));
      //	  memcpy( sy.PhmKey, STat->ssp->PhmKey, EQ_RKLEN-1 );
    }
    // The above  block inserted by DAK 27.10.99
    int indk = 0;
    if (sy.DLLim != S_OFF && sy.RSC[mup->L - 1] != QUAN_MOL) {
      int i;
      indk = 1;
      for (i = 0; i < mup->L; i++) {
        sy.DLL[i] = 0.;
        sy.RSC[i] = QUAN_MOL;
        if (sy.DULim != S_OFF)
          sy.RLC[i] = BOTH_LIM;
        else
          sy.RLC[i] = LOWER_LIM;
      }
    }
    if (sy.DULim != S_OFF && (indk == 1 || sy.RSC[mup->L - 1] != QUAN_MOL)) {
      int i;
      for (i = 0; i < mup->L; i++) {
        sy.DUL[i] = 1e6;
        sy.RSC[i] = QUAN_MOL;
        if (sy.DLLim != S_OFF)
          sy.RLC[i] = BOTH_LIM;
        else
          sy.RLC[i] = UPPER_LIM;
      }
    }
    // The above block inserted by KD on 13.05.02

    if (reBuildType == VF3_1)
      setDefData();

    mark_ic_to_dc();
    mark_dc_to_ph();
    mark_ph_to_dc();
    mark_dc_to_ic();
    mark_ic_to_bc();
    make_syst_sizes(); //         make_syst();
    contents_changed = true;
  }
}

// Exit IComp window => change IComp selections
void TSyst::ICompExit() {
  mark_ic_to_bc();
  mark_ic_to_dc();
  mark_dc_to_ph();
}

// Exit DComp window => change DComp selections
void TSyst::DCompExit() {
  mark_dc_to_ph();
  mark_dc_to_ic();
  mark_ic_to_bc();
  // Sveta 17/05/99    set_aqu_gas_phase();
}

// Exit Phase window => change Phas selections

void TSyst::PhaseExit() {
  // Sveta 17/05/99    set_aqu_gas_phase();
  mark_ph_to_dc();
  mark_dc_to_ic();
  mark_ic_to_bc();
}

namespace {
inline void recalcMcdcRowBal(float row[DMCDC]) {
  bool anySet = false;
  float sum = 0.0f;
  for (int p = CHARGE_ON_A; p <= CHARGE_ON_C; ++p) {
    if (!IsFloatEmpty(row[p])) {
      sum += row[p];
      anySet = true;
    }
  }
  row[CHARGE_BAL] = anySet ? sum : FLOAT_EMPTY;
}
} // namespace

// System test functions ( chek system arrays )
void TSyst::SyTest() {
  RMULTS *mup = TRMults::sm->GetMU();
  //  if( contentsChanged == false )     // no changes
  //      return;
  if (strchr(rt[RT_SYSEQ]->PackKey(), '*') != NULL)
    Error("The system is not defined! ",
          "Please, create a new record key\n and specify bulk composition of "
          "the system");

  // Added as bugfix for System remake  08.02.2010 DK
  if (sy.PE != S_OFF && mup->ICC[mup->N - 1] == IC_CHARGE)
    sy.Icl[mup->N - 1] = S_ON;
  if (sy.PE == S_OFF && mup->ICC[mup->N - 1] == IC_CHARGE)
    sy.Icl[mup->N - 1] = S_OFF;

  if (sy.mCDc && mup->Lads > 0) {
    for (long int ja = 0; ja < mup->Lads; ++ja)
      recalcMcdcRowBal(sy.mCDc[ja]);
  }

  mark_ic_to_dc();
  mark_dc_to_ph();
  mark_ph_to_dc();
  mark_dc_to_ic();
  mark_ic_to_bc();
  make_syst();
}

void TSyst::SyTestSizes() {
  //  if( contentsChanged == false )     // no changes
  //      return;
  if (strchr(rt[RT_SYSEQ]->PackKey(), '*') != NULL)
    Error("The system is not defined! ",
          "Please, create a new record key\n and specify bulk composition of "
          "the system");
  mark_ic_to_dc();
  mark_dc_to_ph();
  mark_ph_to_dc();
  mark_dc_to_ic();
  mark_ic_to_bc();
  make_syst_sizes();
}

// #define ms(i,j) (sy.MaSdj[(j)+(i)*D_F_CD_NP])
//  added 25.10.2004 by KD

// Set default informations to arrays
void TSyst::setDefData() {
  int i, j, k;
  RMULTS *mup = TRMults::sm->GetMU();

  if (sy.B)
    memset(sy.B, 0, mup->N * sizeof(double));
  if (mup->La && sy.PbAC != S_OFF) {
    memset(sy.Acl, S_REM, mup->La);
    memset(sy.XAun, QUAN_GRAM, mup->La);
    memset(sy.XeA, 0, mup->La * sizeof(double));
  }
  if (sy.PbIC != S_OFF) {
    memset(sy.Icl, S_REM, mup->N);
    memset(sy.BIun, QUAN_MOL, mup->N);
    memset(sy.BI, 0, mup->N * sizeof(double));
  }
  if (sy.PbIC != S_OFF && sy.PdelB != S_OFF)
    memset(sy.delB, 0, mup->N * sizeof(double));
  if (sy.PbDC != S_OFF) {
    memset(sy.Dcl, S_REM, mup->L);
    memset(sy.XDun, QUAN_MOL, mup->L);
    memset(sy.XeD, 0, mup->L * sizeof(double));
    sy.PbDC = S_ON;
  }
  memset(sy.Pcl, S_REM, mup->Fi);
  if (sy.PbPH != S_OFF) {
    //       memset( sy.Pcl, S_REM, mup->Fi );
    memset(sy.XPun, QUAN_GRAM, mup->Fi);
    memset(sy.Phm, 0, mup->Fi * sizeof(double));
  }
  if (sy.DLLim != S_OFF) {
    for (i = 0; i < mup->L; i++) {
      sy.DLL[i] = 0.;
      sy.RSC[i] = QUAN_MOL;
      if (sy.DULim != S_OFF)
        sy.RLC[i] = BOTH_LIM;
      else
        sy.RLC[i] = LOWER_LIM;
    }
  }
  if (sy.DULim != S_OFF) {
    for (i = 0; i < mup->L; i++) {
      sy.DUL[i] = 1e6;
      sy.RSC[i] = QUAN_MOL;
      if (sy.DLLim != S_OFF)
        sy.RLC[i] = BOTH_LIM;
      else
        sy.RLC[i] = UPPER_LIM;
    }
  }
  if (sy.PLLim != S_OFF) {
    for (i = 0; i < mup->Fi; i++) {
      sy.PLL[i] = 0.;
      sy.RFSC[i] = QUAN_MOL;
      if (sy.PULim != S_OFF)
        sy.RFLC[i] = BOTH_LIM;
      else
        sy.RFLC[i] = UPPER_LIM;
    }
  }
  if (sy.PULim != S_OFF) {
    for (i = 0; i < mup->Fi; i++) {
      sy.PUL[i] = 1e6;
      sy.RFSC[i] = QUAN_MOL;
      if (sy.PLLim != S_OFF)
        sy.RFLC[i] = BOTH_LIM;
      else
        sy.RFLC[i] = UPPER_LIM;
    }
  }
  if (sy.PSATT != S_OFF && sy.SATC)
    memset(sy.SATC, A_EMPTY, mup->Lads * MNCAS); // Modified: MNCAS=4
  //        memset( sy.SATC, A_EMPTY, /* SAT_INDEF,*/ mup->Ls*2 );
  if (sy.PMaSdj != S_OFF && sy.NsTm > 0 && sy.MASDJ) {
    for (i = 0; i < mup->Lads; i++) {
      for (j = 0; j < DNFCN; j++)
        sy.MASDJ[i][j] = FLOAT_EMPTY; // SCM Modernization: DNFCN=4
      if (sy.mCDc) {
        for (j = 0; j < DMCDC; j++)
          sy.mCDc[i][j] = FLOAT_EMPTY; // SCM Modernization: DMCDC=4
      }
    }
  }
  if (sy.PNfsp != S_OFF && sy.NsTm > 0 && sy.SCMC && sy.Nfsp) {
    memset(sy.SCMC, A_EMPTY, mup->Fia * MNST * NSCMC);
    for (k = 0; k < mup->Fia; k++) {
      for (i = 0; i < NSURFSITES; i++) {
        for (j = 0; j < NFSIT; j++)
          sy.Nfsp[k][i][j] =
              FLOAT_EMPTY; // SCM Modernization: [mu.Fia][NSURFSITES=8][NFSIT=4]
      }
      for (i = 0; i < MNST; i++) {
        for (j = 0; j < NSCMC; j++)
          sy.SCMC[k][i][j] =
              A_EMPTY; // SCM Modernization: [mu.Fia][MNST=4][NSCMC=2]
        if (sy.PMaSdt != S_OFF && sy.MASDT) {
          for (j = 0; j < NMSDT; j++)
            sy.MASDT[k][i][j] =
                FLOAT_EMPTY; // SCM Modernization: [mu.Fia][MNST=4][NMSDT=4]
        }
        if (sy.PXfIEC != S_OFF && sy.XfIEC) {
          for (j = 0; j < NCIEC; j++)
            sy.XfIEC[k][i][j] =
                FLOAT_EMPTY; // SCM Modernization: [mu.Fia][MNST=4][NCIEC=2]
        }
        if (sy.PXlam != S_OFF && sy.Xlam)
          sy.Xlam[k][i] = FLOAT_EMPTY;
        if (sy.PBeq != S_OFF) {
          if (sy.PXcapA != S_OFF && sy.XcapA)
            sy.XcapA[k][i] = FLOAT_EMPTY;
          if (sy.PXcapB != S_OFF && sy.XcapB)
            sy.XcapB[k][i] = FLOAT_EMPTY;
          if (sy.PXcapC != S_OFF && sy.XcapC && sy.XcapZ) {
            sy.XcapC[k][i] = FLOAT_EMPTY; // C3 4LM capacitance density
            sy.XcapZ[k][i] = FLOAT_EMPTY; // f_zeta slip plane parameter
          }
        }
      }
    }
  }
  if (sy.PYOF != S_OFF)
    memset(sy.YOF, 0, mup->Fi * sizeof(double));
  if (sy.PParc != S_OFF)
    memset(sy.Pparc, 0, mup->L * sizeof(double));
  if (sy.PGEX != S_OFF)
    memset(sy.GEX, 0, mup->L * sizeof(double));
  if (sy.PlnGf != S_OFF)
    memset(sy.lnGmf, 0, mup->L * sizeof(double));
  // load start data from phases
  phase_data_load();
  // set selected aqueous and gaseous phase
  // Sveta 17/05/99   set_aqu_gas_phase();
}

// Set default informations to arrays
void TSyst::setDefCheck() {
  RMULTS *mup = TRMults::sm->GetMU();
  if (mup->La && sy.PbAC != S_OFF)
    memset(sy.Acl, S_ON, mup->La);
  if (sy.PbIC != S_OFF)
    memset(sy.Icl, S_ON, mup->N);
  if (sy.PbDC != S_OFF)
    memset(sy.Dcl, S_ON, mup->L);
  memset(sy.Pcl, S_ON, mup->Fi);
}

// Load default informations from phase records into arrays

void TSyst::phase_data_load() {
  time_t crt;
  TPhase *aPH = dynamic_cast<TPhase *>(aMod[RT_PHASE].get());
  RMULTS *mup = TRMults::sm->GetMU();
  aPH->ods_link(0);

  for (short k = 0; k < mup->Fi; k++) {
    aPH->TryRecInp(mup->SF[k], crt, 0);
    switch (mup->PHC[k]) { /* Load begin parametres */
    case PH_AQUEL:
    case PH_FLUID:
    case PH_GASMIX:
    case PH_PLASMA:
    case PH_HCARBL:
    case PH_LIQUID:
    case PH_SINCOND:
    case PH_SIMELT:
    case PH_IONEX:
    case PH_ADSORPT:
      break;
    // case PH_ADSORPT:
    case PH_ADSSBEIL:
    case PH_POLYEL:
    case PH_SORPTION:
      sorption_data_load(aPH, k);
      break;
    case PH_SINDIS:
      /*            if( sy.PAalp != S_OFF )
                      sy.Aalp[k] = aPH->php->Asur;
                  if( sy.PSigm != S_OFF )
                  {
                      sy.Sigm[k][0] = aPH->php->Sigma0;
                      sy.Sigm[k][1] = aPH->php->SigmaG;
                  }
                  if( sy.PXr0h0 != S_OFF )
                  {
                      sy.Xr0h0[k][0] = aPH->php->R0p;
                      sy.Xr0h0[k][1] = aPH->php->h0p;
                  }
                  if( sy.PXepsC != S_OFF )
                  {
                      sy.XEpsC[k][0] = aPH->php->Eps;
                      sy.XEpsC[k][1] = aPH->php->Cond;
                  } */
      break;
    default:; /* Error ! */
    }
    // Moved by DK on 25.07.2006
    if (sy.PAalp != S_OFF)
      sy.Aalp[k] = aPH->php->Asur;
    if (sy.PSigm != S_OFF) {
      sy.Sigm[k][0] = aPH->php->Sigma0;
      sy.Sigm[k][1] = aPH->php->SigmaG;
    }
    if (sy.PXr0h0 != S_OFF) {
      sy.Xr0h0[k][0] = aPH->php->R0p;
      sy.Xr0h0[k][1] = aPH->php->h0p;
    }
    if (sy.PXepsC != S_OFF) {
      sy.XEpsC[k][0] = aPH->php->Eps;
      sy.XEpsC[k][1] = aPH->php->Cond;
    }
  } /* k */
}

// Refresh Tier 1/2/3 sorption parameters and SSA into System from Phase records
// for sorption phases that have php->Res3 == 1.
void TSyst::refresh_sorption_from_phase() {
  time_t crt;
  TPhase *aPH = dynamic_cast<TPhase *>(aMod[RT_PHASE].get());
  RMULTS *mup = TRMults::sm->GetMU();
  if (!aPH || !mup || mup->Fia <= 0)
    return;
  aPH->ods_link(0);

  for (short k = 0; k < mup->Fis; k++) {
    switch (mup->PHC[k]) {
    case PH_ADSSBEIL:
    case PH_POLYEL:
    case PH_SORPTION:
      break;
    default:
      continue;
    }
    aPH->TryRecInp(mup->SF[k], crt, 0);
    if (aPH->php->Res3 == 1) {
      sorption_data_load(aPH, k);
      if (sy.PAalp != S_OFF)
        sy.Aalp[k] = aPH->php->Asur;
      const std::string ph_name =
          char_array_to_string(mup->SF[k], MAXPHNAME);
      gui_logger->info(
          "TSyst::refresh_sorption_from_phase: updated sorption parameters and "
          "Aalp for '{}' (Res3=1, Pcl={})",
          ph_name, sy.Pcl ? static_cast<int>(sy.Pcl[k]) : 0);
    }
  }
}

// #define mp(i,j) (aPH->php->MaSdj[(j)+(i)*D_F_CD_NP])
//  Added on 25.10.2004 by KD

// SCM Modernization: Load default informations from sorption phases into 3-D /
// 2-D arrays
void TSyst::sorption_data_load(TPhase *aPH, int kph) {
  int ist, isi, i, j, jb = 0, je, jp, k;
  unsigned ii, pnDC;
  RMULTS *mup = TRMults::sm->GetMU();

  if (kph < 0 || kph >= mup->Fis)
    return;
  k = kph - (mup->Fis - mup->Fia); // Arrays for sorption phases only
  if (k < 0 || k >= mup->Fia)
    return;

  // SCM Modernization: Tier 1: Surface types / domains (MNST=4) SCMC_EILM_CODE
  // = 0, SCMC_SACT_CODE = 1,
  for (ist = 0; ist < MNST; ist++) {
    if (ist < aPH->php->NsuT) {
      if (sy.PNfsp != S_OFF) {
        if (sy.SCMC && aPH->php->SCMC) {
          // SCM Modernization: SCMC[MNST][NSCMC=2] ->
          // SCMC[mu.Fia][MNST][NSCMC=2]
          sy.SCMC[k][ist][SCMC_EILM_CODE] =
              aPH->php->SCMC[ist][SCMC_EILM_CODE]; // EIL model code
          sy.SCMC[k][ist][SCMC_SACT_CODE] =
              aPH->php->SCMC[ist][SCMC_SACT_CODE]; // Domain SACT code
        }
        if (sy.MASDT && aPH->php->MASDT) {
          // SCM Modernization: MASDT[MNST][NMSDT=4] ->
          // MASDT[mu.Fia][MNST][NMSDT=4]
          for (int c = 0; c < NMSDT; c++)
            sy.MASDT[k][ist][c] = aPH->php->MASDT[ist][c];
        }
      }

      // SCM Modernization: XfIEC[MNST][NCIEC=2] -> XfIEC[mu.Fia][MNST][NCIEC=2]
      if (sy.PXfIEC != S_OFF && sy.XfIEC && aPH->php->XfIEC) {
        for (int c = 0; c < NCIEC; c++)
          sy.XfIEC[k][ist][c] = aPH->php->XfIEC[ist][c];
      }

      // SCM Modernization: Connections from CapT[MNST][NCAZP=4] to separate 2D
      // arrays XcapA..Z[mu.Fia][MNST]
      if (aPH->php->CapT) {
        if (sy.PXcapA != S_OFF && sy.XcapA)
          sy.XcapA[k][ist] =
              aPH->php
                  ->CapT[ist][CAPT_A_CAPD]; // C1 inner capacitance density F/m2
        if (sy.PXcapB != S_OFF && sy.XcapB)
          sy.XcapB[k][ist] =
              aPH->php
                  ->CapT[ist][CAPT_B_CAPD]; // C2 outer capacitance density F/m2
        if (sy.PXcapC != S_OFF && sy.XcapC && sy.XcapZ) {
          sy.XcapC[k][ist] =
              aPH->php
                  ->CapT[ist][CAPT_C_CAPD]; // C3 4LM capacitance density F/m2
          sy.XcapZ[k][ist] =
              aPH->php->CapT[ist][CAPT_F_ZETA]; // f_zeta electrokinetic slip
                                                // plane locatopm, in fraction
                                                // of Debye length
        }
      }
    } else {
      if (sy.PNfsp != S_OFF) {
        if (sy.SCMC) {
          sy.SCMC[k][ist][SCMC_EILM_CODE] = SC_NOT_USED;
          sy.SCMC[k][ist][SCMC_SACT_CODE] = SC_NOT_USED;
        }
        if (sy.MASDT) {
          for (int c = 0; c < NMSDT; c++)
            sy.MASDT[k][ist][c] = FLOAT_EMPTY;
        }
      }
      if (sy.PXfIEC != S_OFF && sy.XfIEC) {
        for (int c = 0; c < NCIEC; c++)
          sy.XfIEC[k][ist][c] = FLOAT_EMPTY;
      }
      if (sy.PXcapA != S_OFF && sy.XcapA)
        sy.XcapA[k][ist] = FLOAT_EMPTY;
      if (sy.PXcapB != S_OFF && sy.XcapB)
        sy.XcapB[k][ist] = FLOAT_EMPTY;
      if (sy.PXcapC != S_OFF && sy.XcapC && sy.XcapZ) {
        sy.XcapC[k][ist] = FLOAT_EMPTY;
        sy.XcapZ[k][ist] = FLOAT_EMPTY;
      }
    }
  } /* end for ist (Tier 1) */

  // SCM Modernization: Tier 2: Surface site types FsiT[NSURFSITES=8][NFSIT=4]
  // -> Nfsp[mu.Fia][NSURFSITES=8][NFSIT=4]
  if (sy.PNfsp != S_OFF && sy.Nfsp) {
    int eff_nSiT = aPH->php->nSiT;
    if (aPH->php->FsiT) {
      for (isi = 0; isi < NSURFSITES; isi++) {
        const float den = aPH->php->FsiT[isi][FSIT_S_DENSITY];
        const float cap = aPH->php->FsiT[isi][FSIT_S_CAPACITY];
        if ((!IsFloatEmpty(den) && den > 0.0f) ||
            (!IsFloatEmpty(cap) && cap > 0.0f)) {
          if (isi + 1 > eff_nSiT)
            eff_nSiT = isi + 1;
        }
      }
    }
    for (isi = 0; isi < NSURFSITES; isi++) {
      if (isi < eff_nSiT && aPH->php->FsiT) {
        for (int c = 0; c < NFSIT; c++)
          sy.Nfsp[k][isi][c] = aPH->php->FsiT[isi][c];
      } else {
        for (int c = 0; c < NFSIT; c++)
          sy.Nfsp[k][isi][c] = FLOAT_EMPTY;
      }
    }
  }

  // SCM Modernization: Tier 3: Surface species parameters [mu.Lads]
  if (sy.PSATT != S_OFF && sy.PMaSdj != S_OFF && mup->Lads > 0) {
    int ja, kk;
    pnDC = aPH->php->nDC;
    // Calculate indexes of begin and end of list of DC in current phase in
    // RMULTS
    for (i = 0; i < kph; i++)
      jb += mup->Ll[i];
    je = jb + mup->Ll[kph]; // Ls
    for (j = jb; j < je; j++) {
      for (ii = 0; ii < pnDC; ii++) {
        if (!memcmp(mup->SM[j], aPH->php->SM[ii], DC_RKLEN - 4))
          break;
      }
      if (ii >= pnDC)
        continue;
      jp = ii;
      ja = j - (mup->Ls - mup->Lads); // index in SATC_, xSmD, MaSdj_, McdC_
                                      // range over sorption phases only
      if (ja < 0 || ja >= mup->Lads)
        continue;
      if (sy.SATC && aPH->php->SATC) {
        for (kk = 0; kk < MNCAS; kk++) // SCM Modernization: MNCAS=4
          sy.SATC[ja][kk] = aPH->php->SATC[jp][kk];
      }
      if (sy.XSMD && aPH->php->XSMD) {
        for (kk = 0; kk < NSURFSITES; kk++) // SCM Modernization: NSURFSITES=8
          sy.XSMD[ja][kk] = aPH->php->XSMD[jp][kk];
      }
      if (sy.MASDJ && aPH->php->MASDJ) {
        for (kk = 0; kk < DNFCN; kk++) // SCM Modernization: DNFCN=4
          sy.MASDJ[ja][kk] = aPH->php->MASDJ[jp][kk];
      }
      if (sy.mCDc && aPH->php->mCDc) {
        for (kk = 0; kk < DMCDC; kk++) // SCM Modernization: DMCDC=4
          sy.mCDc[ja][kk] = aPH->php->mCDc[jp][kk];
        recalcMcdcRowBal(sy.mCDc[ja]);
      }
    } /* end j */
  }
}

// Mark selected aqueous and gaseous phase
void TSyst::set_aqu_gas_phase() {
  RMULTS *mup = TRMults::sm->GetMU();
  for (short k = 0; k < mup->Fi; k++) {
    if (*mup->SF[k] == 'a' || *mup->SF[k] == 'g')
      sy.Pcl[k] = S_OFF;
  }
  sy.Pcl[mup->nAq] = S_ON;
  sy.Pcl[mup->nGas] = S_ON;
  mark_ph_to_dc();
}

// #define mt(i,j) (STat->ssp->MaSdj[(j)+(i)*D_F_CD_NP])
//  Added on 25.10.2004 by KD

// unpack data from TSysEq record
void TSyst::unpackData() {
  short i, j;
  int ind;

  TSysEq *STat = dynamic_cast<TSysEq *>(aMod[RT_SYSEQ].get());
  TProfil *Prf = dynamic_cast<TProfil *>(aMod[RT_PARAM].get());
  RMULTS *mup = TRMults::sm->GetMU();
  //   STat->ods_link(0);
  // copy static data
  memcpy(&sy.N, STat->ssp->DM, 22 * sizeof(short));
  memcpy(&sy.Pmin, STat->ssp->PPm, 20 * sizeof(float));
  bool syseq_out_of_sync = false;
  // copy dynamic data
  if (sy.PbIC != S_OFF && STat->ssp->nnc)
    for (i = 0; i < sy.Na; i++) // nnc no zero in BI
    {
      ind = STat->ssp->nnc[i];
      if (ind < 0 || ind >= mup->N) {
        syseq_out_of_sync = true;
        continue;
      }
      sy.BIun[ind] = STat->ssp->BIun[i];
      sy.BI[ind] = STat->ssp->BI[i];
    }
  if (sy.PbAC != S_OFF && mup->La > 0 && STat->ssp->llc)
    for (i = 0; i < sy.La; i++) // llc no zero in XeA
    {
      ind = STat->ssp->llc[i];
      if (ind < 0 || ind >= mup->La) {
        syseq_out_of_sync = true;
        continue;
      }
      sy.Acl[ind] = STat->ssp->Acl[i];
      sy.XAun[ind] = STat->ssp->XAun[i];
      sy.XeA[ind] = STat->ssp->XeA[i];
    }
  if (sy.PbPH != S_OFF && STat->ssp->phc)
    for (i = 0; i < sy.Fib; i++) // phc no zero in Phm
    {
      ind = Prf->indPH(STat->ssp->phc[i]);
      if (ind < 0 || ind >= mup->Fi) {
        syseq_out_of_sync = true;
        continue;
      }
      sy.XPun[ind] = STat->ssp->XPun[i];
      sy.Phm[ind] = STat->ssp->Phm[i];
    }
  if (sy.PbDC != S_OFF && STat->ssp->dcc)
    for (i = 0; i < sy.Lb; i++) // dcc no zero in XeD
    {
      ind = Prf->indDC(STat->ssp->dcc[i]);
      if (ind < 0 || ind >= mup->L) {
        syseq_out_of_sync = true;
        continue;
      }
      sy.XDun[ind] = STat->ssp->XDun[i];
      sy.XeD[ind] = STat->ssp->XeD[i];
    }
  memset(sy.Icl, S_OFF, mup->N);
  if (STat->ssp->nnf)
    for (i = 0; i < sy.N; i++) // nnf IC ON in system
    {
      ind = STat->ssp->nnf[i];
      if (ind < 0 || ind >= mup->N) {
        syseq_out_of_sync = true;
        continue;
      }
      sy.Icl[ind] = S_ON;
      sy.B[ind] = STat->ssp->B[i];
      if (sy.PdelB != S_OFF && sy.PbIC != S_OFF && STat->ssp->delB)
        sy.delB[ind] = STat->ssp->delB[i];
    }
  memset(sy.Pcl, S_ON, mup->Fi);
  if (STat->ssp->phf)
    for (i = 0; i < STat->ssp->DM[22]; i++) // phf phase OFF in system
    {
      ind = Prf->indPH(STat->ssp->phf[i]);
      if (ind < 0 || ind >= mup->Fi) {
        syseq_out_of_sync = true;
        continue;
      }
      sy.Pcl[ind] = S_OFF;
    }
  memset(sy.Dcl, S_ON, mup->L);
  if (STat->ssp->dcf)
    for (i = 0; i < STat->ssp->DM[23]; i++) // dcf dcomp OFF in system
    {
      ind = Prf->indDC(STat->ssp->dcf[i]);
      if (ind < 0 || ind >= mup->L) {
        syseq_out_of_sync = true;
        continue;
      }
      sy.Dcl[ind] = S_OFF;
    }

  // SCM Modernization: Tier 1, Tier 2, and Tier 3 sorption data
  // For legacy syseq records, keep the clean modernized definitions from
  // phase_data_load()
  if (!STat->isLegacyScm()) {
    for (i = 0; i < STat->ssp->DM[20]; i++) // pha Phase ON adsorption
    {
      ind = Prf->indPH(STat->ssp->pha[i]) - (mup->Fis - mup->Fia);
      if (ind < 0 || ind >= mup->Fia) {
        syseq_out_of_sync = true;
        continue;
      }

      bool phase_has_nfsp = false;
      if (sy.Nfsp) {
        for (int s = 0; s < NSURFSITES; s++) {
          if (!IsFloatEmpty(sy.Nfsp[ind][s][FSIT_S_DENSITY]) &&
              sy.Nfsp[ind][s][FSIT_S_DENSITY] > 0.0f) {
            phase_has_nfsp = true;
            break;
          }
        }
      }
      bool syseq_has_nfsp = false;
      if (STat->ssp->Nfsp) {
        for (int s = 0; s < NSURFSITES; s++) {
          if (!IsFloatEmpty(STat->ssp->Nfsp[i][s][FSIT_S_DENSITY]) &&
              STat->ssp->Nfsp[i][s][FSIT_S_DENSITY] > 0.0f) {
            syseq_has_nfsp = true;
            break;
          }
        }
      }
      bool syseq_has_legacy_masdt = false;
      if (STat->ssp->MASDT) {
        for (j = 0; j < MNST; j++) {
          if (!IsFloatEmpty(STat->ssp->MASDT[i][j][MSDT_FSUTSA]) &&
              STat->ssp->MASDT[i][j][MSDT_FSUTSA] > 1.0001f) {
            syseq_has_legacy_masdt = true;
            break;
          }
        }
      }
      if ((phase_has_nfsp && !syseq_has_nfsp) || syseq_has_legacy_masdt) {
        const int mu_ph = ind + (mup->Fis - mup->Fia);
        const std::string ph_name =
            (mu_ph >= 0 && mu_ph < mup->Fi)
                ? char_array_to_string(mup->SF[mu_ph], MAXPHNAME)
                : std::to_string(mu_ph);
        gui_logger->warn(
            "TSyst::LoadSys: keeping Phase Tier 1/2 sorption data for '{}' "
            "(mu_idx={}, stale SysEq sorption data: phase_has_nfsp={}, "
            "syseq_has_nfsp={}, syseq_has_legacy_masdt={})",
            ph_name, mu_ph, phase_has_nfsp, syseq_has_nfsp,
            syseq_has_legacy_masdt);
        continue;
      }

      // SCM Modernization: Tier 1 surface types / domains (MNST=4)
      for (j = 0; j < MNST; j++) {
        if (sy.PNfsp != S_OFF) {
          if (sy.SCMC && STat->ssp->SCMC) {
            for (int c = 0; c < NSCMC; c++)
              sy.SCMC[ind][j][c] =
                  STat->ssp->SCMC[i][j][c]; // SCM Modernization:
                                            // [sy.Fia][MNST=4][NSCMC=2]
          }
          if (sy.MASDT && STat->ssp->MASDT) {
            for (int c = 0; c < NMSDT; c++)
              sy.MASDT[ind][j][c] =
                  STat->ssp->MASDT[i][j][c]; // SCM Modernization:
                                             // [sy.Fia][MNST=4][NMSDT=4]
          }
        }
        if (sy.PXcapA != S_OFF && sy.XcapA && STat->ssp->XcapA)
          sy.XcapA[ind][j] = STat->ssp->XcapA[i][j];
        if (sy.PXcapB != S_OFF && sy.XcapB && STat->ssp->XcapB)
          sy.XcapB[ind][j] = STat->ssp->XcapB[i][j];
        if (sy.PXcapC != S_OFF && sy.XcapC && sy.XcapZ && STat->ssp->XcapC &&
            STat->ssp->XcapZ) {
          sy.XcapC[ind][j] = STat->ssp->XcapC[i][j]; // C3 (4LM)
          sy.XcapZ[ind][j] = STat->ssp->XcapZ[i][j]; // f_zeta
        }
        if (sy.PXfIEC != S_OFF && sy.XfIEC && STat->ssp->XfIEC) {
          for (int c = 0; c < NCIEC; c++)
            sy.XfIEC[ind][j][c] =
                STat->ssp->XfIEC[i][j][c]; // SCM Modernization:
                                           // [sy.Fia][MNST=4][NCIEC=2]
        }
        if (sy.PXlam != S_OFF && sy.Xlam && STat->ssp->Xlam)
          sy.Xlam[ind][j] = STat->ssp->Xlam[i][j];
      }
      // SCM Modernization: Tier 2 surface site types (NSURFSITES=8)
      if (syseq_has_nfsp && sy.PNfsp != S_OFF && sy.Nfsp && STat->ssp->Nfsp) {
        for (j = 0; j < NSURFSITES; j++) {
          for (int c = 0; c < NFSIT; c++)
            sy.Nfsp[ind][j][c] = STat->ssp->Nfsp[i][j][c]; // SCM Modernization:
          // [sy.Fia][NSURFSITES=8][NFSIT=4]
        }
      }
    }

    // SCM Modernization: Tier 3 surface species parameters (SATC, MASDJ, XSMD, mCDc)
    // are intrinsic to the Phase definition and are not persisted in TSysEq.
    // They are already loaded and name-matched accurately by phase_data_load() -> sorption_data_load().
    // Overwriting them from STat->ssp is avoided as STat->ssp may contain stale or shifted data.
  } else {
    phase_data_load();
  }
  if ((sy.PULim != S_OFF || sy.PLLim != S_OFF) && STat->ssp->phk)
    for (i = 0; i < sy.Fik; i++) // phk  no zero in PUL/PLL
    {
      ind = Prf->indPH(STat->ssp->phk[i]);
      if (ind < 0 || ind >= mup->Fi) {
        syseq_out_of_sync = true;
        continue;
      }

      if (sy.PULim != S_OFF)
        sy.PUL[ind] = STat->ssp->PUL[i];
      if (sy.PLLim != S_OFF)
        sy.PLL[ind] = STat->ssp->PLL[i];
      sy.RFLC[ind] = STat->ssp->RFLC[i];
      sy.RFSC[ind] = STat->ssp->RFSC[i];
    }
  if ((sy.DULim != S_OFF || sy.DLLim != S_OFF) && STat->ssp->dck)
    for (i = 0; i < sy.Lk; i++) // dck  no zero in DUL/DLL
    {
      ind = Prf->indDC(STat->ssp->dck[i]);
      if (ind < 0 || ind >= mup->L) {
        syseq_out_of_sync = true;
        continue;
      }

      if (sy.DULim != S_OFF)
        sy.DUL[ind] = STat->ssp->DUL[i];
      if (sy.DLLim != S_OFF)
        sy.DLL[ind] = STat->ssp->DLL[i];
      sy.RLC[ind] = STat->ssp->RLC[i];
      sy.RSC[ind] = STat->ssp->RSC[i];
    }
  if (STat->ssp->dce)
    for (i = 0; i < sy.Le; i++) // dce  no zero in GEX/lnGmf
    {
      ind = Prf->indDC(STat->ssp->dce[i]);
      if (ind < 0 || ind >= mup->L) {
        syseq_out_of_sync = true;
        continue;
      }

      if (sy.PGEX != S_OFF)
        sy.GEX[ind] = STat->ssp->GEX[i];
      if (sy.PlnGf != S_OFF)
        sy.lnGmf[ind] = STat->ssp->lnGmf[i];
      if (sy.PParc != S_OFF)
        sy.Pparc[ind] = STat->ssp->Pparc[i];
    }
  if (STat->ssp->phe)
    for (i = 0; i < sy.Fie; i++) // phe  no zero in YOF/Aalp
  {
    ind = Prf->indPH(STat->ssp->phe[i]);
    if (ind < 0 || ind >= mup->Fi) {
      syseq_out_of_sync = true;
      continue;
    }

    if (sy.PAalp != S_OFF)
      sy.Aalp[ind] = STat->ssp->Aalp[i];
    if (sy.PYOF != S_OFF)
      sy.YOF[ind] = STat->ssp->YOF[i];
    if (sy.PSigm != S_OFF) {
      sy.Sigm[ind][0] = STat->ssp->Sigm[i][0];
      sy.Sigm[ind][1] = STat->ssp->Sigm[i][1];
    }
    if (sy.PXr0h0 != S_OFF) {
      sy.Xr0h0[ind][0] = STat->ssp->Xr0h0[i][0];
      sy.Xr0h0[ind][1] = STat->ssp->Xr0h0[i][1];
    }
    if (sy.PXepsC != S_OFF) {
      sy.XEpsC[ind][0] = STat->ssp->XEpsC[i][0];
      sy.XEpsC[ind][1] = STat->ssp->XEpsC[i][1];
    }
  }
  if (!STat->isLegacyScm()) {
    refresh_sorption_from_phase();
  }
  // set sy.Ll and reconcile SysEq selections/dimensions if RMULTS changed
  short ii = 0, Nn;
  bool off_phase_has_on_dc = false;
  bool on_phase_has_zero_dc = false;
  short rec_Fi = 0, rec_Fis = 0, rec_Fia = 0;
  short rec_L = 0, rec_Ls = 0, rec_Lsor = 0;
  short rec_Lw = 0, rec_Lg = 0, rec_Lhc = 0;
  for (i = 0, j = 0; i < mup->Fi; i++) {
    Nn = mup->Ll[i];
    ii += Nn;
    sy.Ll[i] = 0;
    for (; j < ii; j++) {
      if (sy.Dcl[j] != S_OFF) {
        if (sy.Pcl[i] == S_OFF)
          off_phase_has_on_dc = true;
        else
          sy.Ll[i]++;
      }
    }
    if (sy.Pcl[i] != S_OFF && sy.Ll[i] == 0)
      on_phase_has_zero_dc = true;
  }
  for (i = 0, j = 0, ii = 0; i < mup->Fi; i++) {
    Nn = mup->Ll[i];
    ii += Nn;
    bool phase_on = (sy.Pcl[i] != S_OFF && sy.Ll[i] > 0);
    if (phase_on) {
      rec_Fi++;
      if (i < mup->Fis) {
        rec_Fis++;
        rec_Ls += sy.Ll[i];
        if (mup->PHC[i] == PH_SORPTION || mup->PHC[i] == PH_ADSSBEIL ||
            mup->PHC[i] == PH_POLYEL)
          rec_Fia++;
      }
      if (mup->PHC[i] == PH_PLASMA || mup->PHC[i] == PH_GASMIX ||
          mup->PHC[i] == PH_FLUID)
        rec_Lg += sy.Ll[i];
      else if (mup->PHC[i] == PH_HCARBL)
        rec_Lhc = sy.Ll[i];
    }
    for (; j < ii; j++) {
      if (phase_on && sy.Dcl[j] != S_OFF) {
        rec_L++;
        switch (mup->DCC[j]) {
        case DC_AQ_PROTON:
        case DC_AQ_ELECTRON:
        case DC_AQ_SPECIES:
        case DC_AQ_SURCOMP:
          rec_Lw++;
          break;
        default:
          break;
        }
      }
    }
  }
  if (rec_Fia > 0) {
    for (j = std::max(0, mup->Ls - mup->Lads); j < mup->Ls; j++) {
      if (sy.Dcl[j] != S_OFF && (strchr(SORPTION_DC, mup->DCC[j]) != NULL)) {
        // Count only if its owning phase is also ON
        short p_sum = 0;
        bool p_on = false;
        for (i = 0; i < mup->Fis; i++) {
          if (j < p_sum + mup->Ll[i]) {
            p_on = (sy.Pcl[i] != S_OFF && sy.Ll[i] > 0);
            break;
          }
          p_sum += mup->Ll[i];
        }
        if (p_on)
          rec_Lsor++;
      }
    }
  }
  if (syseq_out_of_sync || off_phase_has_on_dc || on_phase_has_zero_dc ||
      rec_Fi != sy.Fi || rec_Fis != sy.Fis || rec_Fia != sy.Fia ||
      rec_L != sy.L || rec_Ls != sy.Ls || rec_Lsor != sy.Lsor) {
    gui_logger->warn(
        "TSyst::unpackData: SysEq record out of sync with RMULTS "
        "(mu Fi={}, L={}; stored sy Fi={}, Fis={}, Fia={}, L={}, Ls={}, Lsor={} "
        "-> reconciled Fi={}, Fis={}, Fia={}, L={}, Ls={}, Lsor={}, "
        "oob={}, off_ph_on_dc={}, on_ph_0dc={}); reconciling Pcl/Dcl/Ll and "
        "clearing cached equilibrium state",
        mup->Fi, mup->L, sy.Fi, sy.Fis, sy.Fia, sy.L, sy.Ls, sy.Lsor, rec_Fi,
        rec_Fis, rec_Fia, rec_L, rec_Ls, rec_Lsor, syseq_out_of_sync,
        off_phase_has_on_dc, on_phase_has_zero_dc);
    for (i = 0, j = 0, ii = 0; i < mup->Fi; i++) {
      Nn = mup->Ll[i];
      ii += Nn;
      if (sy.Pcl[i] == S_OFF) {
        for (; j < ii; j++)
          sy.Dcl[j] = S_OFF;
        sy.Ll[i] = 0;
      } else {
        j = ii;
        if (sy.Ll[i] == 0)
          sy.Pcl[i] = S_OFF;
      }
    }
    sy.Fi = rec_Fi;
    sy.Fis = rec_Fis;
    sy.Fia = rec_Fia;
    sy.L = rec_L;
    sy.Ls = rec_Ls;
    sy.Lsor = rec_Lsor;
    sy.Lw = rec_Lw;
    sy.Lg = rec_Lg;
    sy.Lhc = rec_Lhc;
    STat->setCalcFlag(false);
  }
  sy.LO = (short)Prf->indDC(sy.LO);
  if (sy.LO < 0 || sy.LO >= mup->L || mup->DCC[sy.LO] != DC_AQ_SOLVENT ||
      sy.Dcl[sy.LO] == S_OFF) {
    for (j = 0; j < mup->L; j++) {
      if (sy.Dcl[j] != S_OFF && mup->DCC[j] == DC_AQ_SOLVENT) {
        sy.LO = j;
        break;
      }
    }
  }
}

// packed system arrays (get size and alloc memory)
void TSyst::setSizes() {
  short i;
  TProfil *aPa = dynamic_cast<TProfil *>(aMod[RT_PARAM].get());
  TSysEq *STat = dynamic_cast<TSysEq *>(aMod[RT_SYSEQ].get());
  RMULTS *mup = TRMults::sm->GetMU();
  //  STat->ods_link(0); did before

  // ICOMP
  sy.Na = sy.N = 0;
  for (i = 0; i < mup->N; i++) {
    if (sy.PbIC != S_OFF)
      if (fabs(sy.BI[i]) > aPa->pa.p.DB)
        sy.Na++;
    if (sy.Icl[i] == S_ON)
      sy.N++;
  }
  // COMPOS
  sy.La = 0;
  if (sy.PbAC != S_OFF && mup->La > 0)
    for (i = 0; i < mup->La; i++) {
      if (sy.Acl[i] != S_OFF && (fabs(sy.XeA[i]) > aPa->pa.p.DB))
        sy.La++;
    }
  // PHASE
  sy.Fib = sy.Fia = sy.Fie = sy.Fik = 0;
  STat->ssp->DM[22] = 0;
  for (i = 0; i < mup->Fi; i++) {
    if (sy.PbPH != S_OFF)
      if (fabs(sy.Phm[i]) > aPa->pa.p.DB)
        sy.Fib++;
    if (sy.Pcl[i] == S_OFF)
      STat->ssp->DM[22]++;
    if ((sy.PULim != S_OFF && fabs(sy.PUL[i]) > aPa->pa.p.DB) ||
        (sy.PLLim != S_OFF && fabs(sy.PLL[i]) > aPa->pa.p.DB))
      sy.Fik++;
    if ((sy.PAalp != S_OFF && fabs(sy.Aalp[i]) > aPa->pa.p.DB) ||
        (sy.PYOF != S_OFF && fabs(sy.YOF[i]) > aPa->pa.p.DB))
      sy.Fie++;
    if (i >= mup->Fis)
      continue;
    if (sy.Pcl[i] != S_OFF && (mup->PHC[i] == PH_SORPTION ||
                               mup->PHC[i] == PH_ADSSBEIL ||
                               mup->PHC[i] == PH_POLYEL))
      sy.Fia++;
  }
  // DCOMP
  sy.Lb = sy.Lsor = sy.Le = sy.Lk = 0;
  STat->ssp->DM[23] = 0;
  for (i = 0; i < mup->L; i++) // llc no zero in XeA
  {
    if (sy.PbDC != S_OFF)
      if (fabs(sy.XeD[i]) > aPa->pa.p.DB)
        sy.Lb++;
    if (sy.Dcl[i] == S_OFF)
      STat->ssp->DM[23]++;
    if ((sy.PGEX != S_OFF && fabs(sy.GEX[i]) > aPa->pa.p.DB) ||
        (sy.PlnGf != S_OFF && fabs(sy.lnGmf[i]) > aPa->pa.p.DB))
      sy.Le++;
    if ((sy.DULim != S_OFF && sy.DUL[i] < 1e6 /*> aPa->pa.p.DB*/) ||
        (sy.DLLim != S_OFF && sy.DLL[i] > 0 /*aPa->pa.p.DB */))
      sy.Lk++;

    if (i >= mup->Ls)
      continue;

    if (sy.Fia > 0 && i >= (mup->Ls - mup->Lads) && sy.Dcl[i] != S_OFF &&
        (strchr(SORPTION_DC, mup->DCC[i]) != NULL))
      sy.Lsor++;
  }
  // copy static data
  memcpy(STat->ssp->switches, &sy.PE, 38 * sizeof(char));
  memcpy(STat->ssp->DM, &sy.N, 22 * sizeof(short));
  memcpy(STat->ssp->PPm, &sy.Pmin, 20 * sizeof(float));
  //  STat->dyn_new();
}

// packed system arrays (get size and alloc memory)

void TSyst::packData() {
  short i, i1, i2, i3, i4, i5, j;
  TProfil *aPa = dynamic_cast<TProfil *>(aMod[RT_PARAM].get());
  TSysEq *STat = dynamic_cast<TSysEq *>(aMod[RT_SYSEQ].get());
  RMULTS *mup = TRMults::sm->GetMU();

  // ICOMP
  for (i = 0, i1 = 0, i2 = 0; i < mup->N; i++) {
    if (sy.PbIC != S_OFF)
      if (fabs(sy.BI[i]) > aPa->pa.p.DB) // nnc no zero in BI
      {
        ErrorIf(i1 >= sy.Na, GetName(), "sy.Na Invalid count");
        STat->ssp->nnc[i1] = i;
        STat->ssp->BIun[i1] = sy.BIun[i];
        STat->ssp->BI[i1++] = sy.BI[i];
      }
    if (sy.Icl[i] == S_ON) // nnf IC ON in system
    {
      ErrorIf(i2 >= sy.N, GetName(), "sy.N Invalid count");
      STat->ssp->nnf[i2] = i;
      STat->ssp->B[i2] = sy.B[i];
      if (sy.PdelB != S_OFF && sy.PbIC != S_OFF)
        STat->ssp->delB[i2] = sy.delB[i];
      i2++;
    }
  }
  // COMPOS
  if (sy.PbAC != S_OFF && mup->La > 0)
    for (i = 0, i1 = 0; i < mup->La; i++) // llc no zero in XeA
      if (sy.Acl[i] != S_OFF && (fabs(sy.XeA[i]) > aPa->pa.p.DB)) {
        ErrorIf(i1 >= sy.La, GetName(), "sy.La Invalid count");
        STat->ssp->llc[i1] = i;
        STat->ssp->Acl[i1] = sy.Acl[i];
        STat->ssp->XAun[i1] = sy.XAun[i];
        STat->ssp->XeA[i1++] = sy.XeA[i];
      }
  // PHASE
  for (i = 0, i1 = 0, i2 = 0, i3 = 0, i4 = 0, i5 = 0; i < mup->Fi; i++) {
    if (sy.PbPH != S_OFF)
      if (fabs(sy.Phm[i]) > aPa->pa.p.DB) // phc no zero in Phm
      {
        ErrorIf(i1 >= sy.Fib, GetName(), "sy.Fib Invalid count");
        STat->ssp->phc[i1] = i;
        STat->ssp->XPun[i1] = sy.XPun[i];
        STat->ssp->Phm[i1++] = sy.Phm[i];
      }
    if (sy.Pcl[i] == S_OFF) // phf phase OFF in system
    {
      ErrorIf(i2 >= STat->ssp->DM[22], GetName(), "mu.Fi-sy.Fi Invalid count");
      STat->ssp->phf[i2++] = i;
    }
    // phk  no zero in PUL/PLL
    if ((sy.PULim != S_OFF && fabs(sy.PUL[i]) > aPa->pa.p.DB) ||
        (sy.PLLim != S_OFF && fabs(sy.PLL[i]) > aPa->pa.p.DB)) {
      ErrorIf(i3 >= sy.Fik, GetName(), "sy.Fik Invalid count");
      STat->ssp->phk[i3] = i;
      if (sy.PULim != S_OFF)
        STat->ssp->PUL[i3] = sy.PUL[i];
      if (sy.PLLim != S_OFF)
        STat->ssp->PLL[i3] = sy.PLL[i];
      STat->ssp->RFLC[i3] = sy.RFLC[i];
      STat->ssp->RFSC[i3++] = sy.RFSC[i];
    }
    // phe  no zero in YOF/Aalp
    if ((sy.PAalp != S_OFF && fabs(sy.Aalp[i]) > aPa->pa.p.DB) ||
        (sy.PYOF != S_OFF && fabs(sy.YOF[i]) > aPa->pa.p.DB)) {
      ErrorIf(i4 >= sy.Fie, GetName(), "sy.Fie Invalid count");
      STat->ssp->phe[i4] = i;
      if (sy.PAalp != S_OFF)
        STat->ssp->Aalp[i4] = sy.Aalp[i];
      if (sy.PYOF != S_OFF)
        STat->ssp->YOF[i4] = sy.YOF[i];
      if (sy.PSigm != S_OFF) {
        STat->ssp->Sigm[i4][0] = sy.Sigm[i][0];
        STat->ssp->Sigm[i4][1] = sy.Sigm[i][1];
      }
      if (sy.PXr0h0 != S_OFF) {
        STat->ssp->Xr0h0[i4][0] = sy.Xr0h0[i][0];
        STat->ssp->Xr0h0[i4][1] = sy.Xr0h0[i][1];
      }
      if (sy.PXepsC != S_OFF) {
        STat->ssp->XEpsC[i4][0] = sy.XEpsC[i][0];
        STat->ssp->XEpsC[i4][1] = sy.XEpsC[i][1];
      }
      i4++;
    }
    if (i >= mup->Fis)
      continue;
    // pha Phase ON adsorbtion  ( mup->PHC[]=='x' || 'z' || 'y' )
    if (sy.Pcl[i] != S_OFF && (mup->PHC[i] == PH_SORPTION ||
                               mup->PHC[i] == PH_ADSSBEIL ||
                               mup->PHC[i] == PH_POLYEL)) {
      ErrorIf(i5 >= sy.Fia, GetName(), "sy.Fia Invalid count");
      STat->ssp->pha[i5] = i;
      int ka = i - (mup->Fis - mup->Fia);
      // SCM Modernization: Tier 1 surface types / domains (MNST=4)
      for (j = 0; j < MNST; j++) {
        if (sy.PNfsp != S_OFF) {
          if (STat->ssp->SCMC) {
            for (int c = 0; c < NSCMC; c++)
              STat->ssp->SCMC[i5][j][c] =
                  sy.SCMC[ka][j]
                         [c]; // SCM Modernization: [sy.Fia][MNST=4][NSCMC=2]
          }
          if (STat->ssp->MASDT) {
            for (int c = 0; c < NMSDT; c++)
              STat->ssp->MASDT[i5][j][c] =
                  sy.MASDT[ka][j]
                          [c]; // SCM Modernization: [sy.Fia][MNST=4][NMSDT=4]
          }
        }
        if (sy.PXcapA != S_OFF && STat->ssp->XcapA)
          STat->ssp->XcapA[i5][j] = sy.XcapA[ka][j];
        if (sy.PXcapB != S_OFF && STat->ssp->XcapB)
          STat->ssp->XcapB[i5][j] = sy.XcapB[ka][j];
        if (sy.PXcapC != S_OFF && STat->ssp->XcapC && STat->ssp->XcapZ) {
          STat->ssp->XcapC[i5][j] = sy.XcapC[ka][j]; // C3 (4LM)
          STat->ssp->XcapZ[i5][j] = sy.XcapZ[ka][j]; // f_zeta
        }
        if (sy.PXfIEC != S_OFF && STat->ssp->XfIEC) {
          for (int c = 0; c < NCIEC; c++)
            STat->ssp->XfIEC[i5][j][c] = sy.XfIEC[ka][j][c];
          // SCM Modernization: [sy.Fia][MNST=4][NCIEC=2]
        }
        if (sy.PXlam != S_OFF && STat->ssp->Xlam)
          STat->ssp->Xlam[i5][j] = sy.Xlam[ka][j];
      }
      // SCM Modernization: Tier 2 surface site types (NSURFSITES=8)
      if (sy.PNfsp != S_OFF && STat->ssp->Nfsp) {
        for (j = 0; j < NSURFSITES; j++) {
          for (int c = 0; c < NFSIT; c++)
            STat->ssp->Nfsp[i5][j][c] =
                sy.Nfsp[ka][j][c]; // SCM Modernization:
                                   // [sy.Fia][NSURFSITES=8][NFSIT=4]
        }
      }
      i5++;
    }
  }

  //  DCOMP
  //    if( STat->ssp->MaSdj ) // Temporary!
  //    {  // realloc to prevent memory corruption for old SysEq records
  //       STat->ssp->MaSdj = (float (*)[DFCN])aObj[o_ssmasdj]->Free();
  //       STat->ssp->MaSdj = (float (*)[DFCN])aObj[ o_ssmasdj]->Alloc(
  //       STat->ssp->DM[4], DFCN, F_ );
  //    }
  for (i = 0, i1 = 0, i2 = 0, i3 = 0, i4 = 0, i5 = 0; i < mup->L; i++) {
    if (sy.PbDC != S_OFF)
      if (fabs(sy.XeD[i]) > aPa->pa.p.DB) // dcc no zero in XeD
      {
        ErrorIf(i1 >= sy.Lb, GetName(), "sy.Lb Invalid count");
        STat->ssp->dcc[i1] = i;
        STat->ssp->XDun[i1] = sy.XDun[i];
        STat->ssp->XeD[i1++] = sy.XeD[i];
      }
    if (sy.Dcl[i] == S_OFF) // dcf dcomp OFF in system
    {
      ErrorIf(i2 >= STat->ssp->DM[23], GetName(), "mu.L-sy.L Invalid count");
      STat->ssp->dcf[i2++] = i;
    }
    // dce  no zero in GEX/lnGmf
    if ((sy.PGEX != S_OFF && fabs(sy.GEX[i]) > aPa->pa.p.DB) ||
        (sy.PlnGf != S_OFF && fabs(sy.lnGmf[i]) > aPa->pa.p.DB)) {
      ErrorIf(i4 >= sy.Le, GetName(), "sy.Le Invalid count");
      STat->ssp->dce[i4] = i;
      if (sy.PGEX != S_OFF)
        STat->ssp->GEX[i4] = sy.GEX[i];
      if (sy.PlnGf != S_OFF)
        STat->ssp->lnGmf[i4] = sy.lnGmf[i];
      if (sy.PParc != S_OFF)
        STat->ssp->Pparc[i4] = sy.Pparc[i];
      i4++;
    }
    // dck  no zero in DUL/DLL
    if ((sy.DULim != S_OFF && sy.DUL[i] < 1.0e6 /*aPa->pa.p.DB */) ||
        (sy.DLLim != S_OFF && sy.DLL[i] > 0 /*aPa->pa.p.DB */)) {
      ErrorIf(i3 >= sy.Lk, GetName(), "sy.Lk Invalid count");
      STat->ssp->dck[i3] = i;
      if (sy.DULim != S_OFF)
        STat->ssp->DUL[i3] = sy.DUL[i];
      if (sy.DLLim != S_OFF)
        STat->ssp->DLL[i3] = sy.DLL[i];
      STat->ssp->RLC[i3] = sy.RLC[i];
      STat->ssp->RSC[i3++] = sy.RSC[i];
    }

    if (i >= mup->Ls)
      continue;

    // dca dcomp ON adsorption  ( mup->DCC[]=='X' ) Sveta 12/09/99 ? to Dima
    if (sy.Fia > 0 && i >= (mup->Ls - mup->Lads) && sy.Dcl[i] != S_OFF &&
        (strchr(SORPTION_DC, mup->DCC[i]) != NULL)) {
      int ia, kk;
      ErrorIf(i5 >= sy.Lsor, GetName(), "sy.Lsor invalid count");
      ia = i - (mup->Ls - mup->Lads);
      STat->ssp->dca[i5] = i;
      //            STat->ssp->dca[i5] = i;
      if (ia >= 0 && ia < mup->Lads) {
        if (sy.PSATT != S_OFF && sy.SATC &&
            STat->ssp->SATC) { // irrev. migration from old structure 27.10.2004
          for (kk = 0; kk < MNCAS; kk++) // SCM Modernization: MNCAS=4
            STat->ssp->SATC[i5][kk] = sy.SATC[ia][kk]; // DC SACT codes etc.
          // no site balance SCMs only
        }
        if (sy.PMaSdj != S_OFF) {
          if (sy.MASDJ && STat->ssp->MASDJ) {
            for (kk = 0; kk < DNFCN; kk++) // SCM Modernization: DNFCN=4
              STat->ssp->MASDJ[i5][kk] =
                  sy.MASDJ[ia][kk]; // DC species parameters
          }
          if (sy.XSMD && STat->ssp->XSMD) {
            for (kk = 0; kk < NSURFSITE; kk++) // SCM Modernization: NSURFSITE=8
              STat->ssp->XSMD[i5][kk] =
                  sy.XSMD[ia][kk]; // species denticity map
          }
          if (sy.mCDc && STat->ssp->mCDc) {
            for (kk = 0; kk < DMCDC; kk++) // SCM Modernization: DMCDC=4
              STat->ssp->mCDc[i5][kk] = sy.mCDc[ia][kk]; // DC charges on planes
          }
        }
      }
      i5++;
    }
  }
  contents_changed = false;
}

// pack system in z_sp_conf mode (save for full project mode)
void TSyst::packData(TCIntArray PHon, TCIntArray PHoff, TCIntArray DCon,
                     TCIntArray DCoff) {
  short i, i1, i2, i3, i4, i5, j;
  uint iOff;
  TProfil *aPa = dynamic_cast<TProfil *>(aMod[RT_PARAM].get());
  TSysEq *STat = dynamic_cast<TSysEq *>(aMod[RT_SYSEQ].get());
  RMULTS *mup = TRMults::sm->GetMU();

  // ICOMP
  for (i = 0, i1 = 0, i2 = 0; i < mup->N; i++) {
    if (sy.PbIC != S_OFF)
      if (fabs(sy.BI[i]) > aPa->pa.p.DB) // nnc no zero in BI
      {
        ErrorIf(i1 >= sy.Na, GetName(), "sy.Na Invalid count");
        STat->ssp->nnc[i1] = i;
        STat->ssp->BIun[i1] = sy.BIun[i];
        STat->ssp->BI[i1++] = sy.BI[i];
      }
    if (sy.Icl[i] == S_ON) // nnf IC ON in system
    {
      ErrorIf(i2 >= sy.N, GetName(), "sy.N Invalid count");
      STat->ssp->nnf[i2] = i;
      STat->ssp->B[i2] = sy.B[i];
      if (sy.PdelB != S_OFF && sy.PbIC != S_OFF)
        STat->ssp->delB[i2] = sy.delB[i];
      i2++;
    }
  }
  // COMPOS
  if (sy.PbAC != S_OFF && mup->La > 0)
    for (i = 0, i1 = 0; i < mup->La; i++) // llc no zero in XeA
      if (sy.Acl[i] != S_OFF && (fabs(sy.XeA[i]) > aPa->pa.p.DB)) {
        ErrorIf(i1 >= sy.La, GetName(), "sy.La Invalid count");
        STat->ssp->llc[i1] = i;
        STat->ssp->Acl[i1] = sy.Acl[i];
        STat->ssp->XAun[i1] = sy.XAun[i];
        STat->ssp->XeA[i1++] = sy.XeA[i];
      }
  // PHASE
  for (i = 0, i1 = 0, i2 = 0, i3 = 0, i4 = 0, i5 = 0, iOff = 0; i < mup->Fi;
       i++) {
    if (sy.PbPH != S_OFF)
      if (fabs(sy.Phm[i]) > aPa->pa.p.DB) // phc no zero in Phm
      {
        ErrorIf(i1 >= sy.Fib, GetName(), "sy.Fib Invalid count");
        STat->ssp->phc[i1] = (short)PHon[i];
        STat->ssp->XPun[i1] = sy.XPun[i];
        STat->ssp->Phm[i1++] = sy.Phm[i];
      }
    if (sy.Pcl[i] == S_OFF) // phf phase OFF in system
    {
      while (iOff < PHoff.size() && PHoff[iOff] < PHon[i]) {
        ErrorIf(i2 >= STat->ssp->DM[22], GetName(),
                "mu.Fi-sy.Fi Invalid count");
        STat->ssp->phf[i2++] = (short)PHoff[iOff++];
      }
      ErrorIf(i2 >= STat->ssp->DM[22], GetName(), "mu.Fi-sy.Fi Invalid count");
      STat->ssp->phf[i2++] = (short)PHon[i];
    }
    // phk  no zero in PUL/PLL
    if ((sy.PULim != S_OFF && fabs(sy.PUL[i]) > aPa->pa.p.DB) ||
        (sy.PLLim != S_OFF && fabs(sy.PLL[i]) > aPa->pa.p.DB)) {
      ErrorIf(i3 >= sy.Fik, GetName(), "sy.Fik Invalid count");
      STat->ssp->phk[i3] = (short)PHon[i];
      if (sy.PULim != S_OFF)
        STat->ssp->PUL[i3] = sy.PUL[i];
      if (sy.PLLim != S_OFF)
        STat->ssp->PLL[i3] = sy.PLL[i];
      STat->ssp->RFLC[i3] = sy.RFLC[i];
      STat->ssp->RFSC[i3++] = sy.RFSC[i];
    }
    // phe  no zero in YOF/Aalp
    if ((sy.PAalp != S_OFF && fabs(sy.Aalp[i]) > aPa->pa.p.DB) ||
        (sy.PYOF != S_OFF && fabs(sy.YOF[i]) > aPa->pa.p.DB)) {
      ErrorIf(i4 >= sy.Fie, GetName(), "sy.Fie Invalid count");
      STat->ssp->phe[i4] = (short)PHon[i];
      if (sy.PAalp != S_OFF)
        STat->ssp->Aalp[i4] = sy.Aalp[i];
      if (sy.PYOF != S_OFF)
        STat->ssp->YOF[i4] = sy.YOF[i];
      if (sy.PSigm != S_OFF) {
        STat->ssp->Sigm[i4][0] = sy.Sigm[i][0];
        STat->ssp->Sigm[i4][1] = sy.Sigm[i][1];
      }
      if (sy.PXr0h0 != S_OFF) {
        STat->ssp->Xr0h0[i4][0] = sy.Xr0h0[i][0];
        STat->ssp->Xr0h0[i4][1] = sy.Xr0h0[i][1];
      }
      if (sy.PXepsC != S_OFF) {
        STat->ssp->XEpsC[i4][0] = sy.XEpsC[i][0];
        STat->ssp->XEpsC[i4][1] = sy.XEpsC[i][1];
      }
      i4++;
    }
    if (i >= mup->Fis)
      continue;
    // pha Phase ON adsorbtion  ( mup->PHC[]=='x' || 'z' || 'y' )
    if (sy.Pcl[i] != S_OFF && (mup->PHC[i] == PH_SORPTION ||
                               mup->PHC[i] == PH_ADSSBEIL ||
                               mup->PHC[i] == PH_POLYEL)) {
      ErrorIf(i5 >= sy.Fia, GetName(), "sy.Fia Invalid count");
      STat->ssp->pha[i5] = (short)PHon[i];
      int ka = i - (mup->Fis - mup->Fia);
      // SCM Modernization: Tier 1 surface types / domains (MNST=4)
      for (j = 0; j < MNST; j++) {
        if (sy.PNfsp != S_OFF) {
          if (STat->ssp->SCMC) {
            for (int c = 0; c < NSCMC; c++)
              STat->ssp->SCMC[i5][j][c] =
                  sy.SCMC[ka][j][c]; // [sy.Fia][MNST=4][NSCMC=2]
          }
          if (STat->ssp->MASDT) {
            for (int c = 0; c < NMSDT; c++)
              STat->ssp->MASDT[i5][j][c] =
                  sy.MASDT[ka][j][c]; // [sy.Fia][MNST=4][NMSDT=4]
          }
        }
        if (sy.PXcapA != S_OFF && STat->ssp->XcapA)
          STat->ssp->XcapA[i5][j] = sy.XcapA[ka][j];
        if (sy.PXcapB != S_OFF && STat->ssp->XcapB)
          STat->ssp->XcapB[i5][j] = sy.XcapB[ka][j];
        if (sy.PXcapC != S_OFF && STat->ssp->XcapC && STat->ssp->XcapZ) {
          STat->ssp->XcapC[i5][j] = sy.XcapC[ka][j]; // C3 (4LM)
          STat->ssp->XcapZ[i5][j] = sy.XcapZ[ka][j]; // f_zeta
        }
        if (sy.PXfIEC != S_OFF && STat->ssp->XfIEC) {
          for (int c = 0; c < NCIEC; c++)
            STat->ssp->XfIEC[i5][j][c] =
                sy.XfIEC[ka][j]
                        [c]; // SCM Modernization: [sy.Fia][MNST=4][NCIEC=2]
        }
        if (sy.PXlam != S_OFF && STat->ssp->Xlam)
          STat->ssp->Xlam[i5][j] = sy.Xlam[ka][j];
      }
      // SCM Modernization: Tier 2 surface site types (NSURFSITES=8)
      if (sy.PNfsp != S_OFF && STat->ssp->Nfsp) {
        for (j = 0; j < NSURFSITES; j++) {
          for (int c = 0; c < NFSIT; c++)
            STat->ssp->Nfsp[i5][j][c] =
                sy.Nfsp[ka][j][c]; // SCM Modernization:
                                   // [sy.Fia][NSURFSITES=8][NFSIT=4]
        }
      }
      i5++;
    }
  }
  while (iOff < PHoff.size()) {
    ErrorIf(i2 >= STat->ssp->DM[22], GetName(), "mu.Fi-sy.Fi Invalid count");
    STat->ssp->phf[i2++] = (short)PHoff[iOff++];
  }

  // DCOMP
  //    if( sy.PMaSdj != S_OFF ) // Temporary!!!!    25.10.2004 KD
  //    {  // realloc to prevent memory corruption for old SysEq records
  //       STat->ssp->MaSdj = (float (*)[DFCN])aObj[o_ssmasdj]->Free();
  //       STat->ssp->MaSdj = (float (*)[DFCN])aObj[ o_symasdj]->Alloc( mup->Ls,
  //       DFCN, F_ );
  //    }
  for (i = 0, i1 = 0, i2 = 0, i3 = 0, i4 = 0, i5 = 0, iOff = 0; i < mup->L;
       i++) {
    if (sy.PbDC != S_OFF)
      if (fabs(sy.XeD[i]) > aPa->pa.p.DB) // dcc no zero in XeD
      {
        ErrorIf(i1 >= sy.Lb, GetName(), "sy.Lb Invalid count");
        STat->ssp->dcc[i1] = (short)DCon[i];
        STat->ssp->XDun[i1] = sy.XDun[i];
        STat->ssp->XeD[i1++] = sy.XeD[i];
      }
    if (sy.Dcl[i] == S_OFF) // dcf dcomp OFF in system
    {
      while (iOff < DCoff.size() && DCoff[iOff] < DCon[i]) {
        ErrorIf(i2 >= STat->ssp->DM[23], GetName(), "mu.L-sy.L Invalid count");
        STat->ssp->dcf[i2++] = (short)DCoff[iOff++];
      }

      ErrorIf(i2 >= STat->ssp->DM[23], GetName(), "mu.L-sy.L Invalid count");
      STat->ssp->dcf[i2++] = (short)DCon[i];
    }
    // dce  no zero in GEX/lnGmf
    if ((sy.PGEX != S_OFF && fabs(sy.GEX[i]) > aPa->pa.p.DB) ||
        (sy.PlnGf != S_OFF && fabs(sy.lnGmf[i]) > aPa->pa.p.DB)) {
      ErrorIf(i4 >= sy.Le, GetName(), "sy.Le invalid count");
      STat->ssp->dce[i4] = (short)DCon[i];
      if (sy.PGEX != S_OFF)
        STat->ssp->GEX[i4] = sy.GEX[i];
      if (sy.PlnGf != S_OFF)
        STat->ssp->lnGmf[i4] = sy.lnGmf[i];
      if (sy.PParc != S_OFF)
        STat->ssp->Pparc[i4] = sy.Pparc[i];
      i4++;
    }
    // dck  no zero in DUL/DLL
    if ((sy.DULim != S_OFF && sy.DUL[i] < 1e6 /*> aPa->pa.p.DB*/) ||
        (sy.DLLim != S_OFF && sy.DLL[i] > 0 /*aPa->pa.p.DB*/)) {
      ErrorIf(i3 >= sy.Lk, GetName(), "sy.Lk Invalid count");
      STat->ssp->dck[i3] = (short)DCon[i];
      if (sy.DULim != S_OFF)
        STat->ssp->DUL[i3] = sy.DUL[i];
      if (sy.DLLim != S_OFF)
        STat->ssp->DLL[i3] = sy.DLL[i];
      STat->ssp->RLC[i3] = sy.RLC[i];
      STat->ssp->RSC[i3++] = sy.RSC[i];
    }

    if (i >= mup->Ls)
      continue;

    // dca dcomp ON adsorption  ( mup->DCC[]=='X' ) Sveta 12/09/99 ? to Dima
    if (sy.Fia > 0 && i >= (mup->Ls - mup->Lads) && sy.Dcl[i] != S_OFF &&
        (strchr(SORPTION_DC, mup->DCC[i]) != NULL)) {
      int ia, kk;
      ErrorIf(i5 >= sy.Lsor, GetName(), "sy.Lsor invalid count");
      ia = i - (mup->Ls - mup->Lads);
      STat->ssp->dca[i5] = (short)DCon[i];
      //            STat->ssp->dca[i5] = i;
      if (ia >= 0 && ia < mup->Lads) {
        if (sy.PSATT != S_OFF && sy.SATC &&
            STat->ssp->SATC) {           // irreversible migration from old data
                                         // structure 27.10.2004
          for (kk = 0; kk < MNCAS; kk++) // SCM Modernization: MNCAS=4
            STat->ssp->SATC[i5][kk] = sy.SATC[ia][kk];
        }
        if (sy.PMaSdj != S_OFF) {
          if (sy.MASDJ && STat->ssp->MASDJ) {
            for (kk = 0; kk < DNFCN; kk++) // SCM Modernization: DNFCN=4
              STat->ssp->MASDJ[i5][kk] = sy.MASDJ[ia][kk];
          }
          if (sy.XSMD && STat->ssp->XSMD) {
            for (kk = 0; kk < NSURFSITE; kk++) // SCM Modernization: NSURFSITE=8
              STat->ssp->XSMD[i5][kk] = sy.XSMD[ia][kk];
          }
          if (sy.mCDc && STat->ssp->mCDc) {
            for (kk = 0; kk < DMCDC; kk++) // SCM Modernization: DMCDC=4
              STat->ssp->mCDc[i5][kk] = sy.mCDc[ia][kk];
          }
        }
      }
      i5++;
    }
  }
  while (iOff < DCoff.size()) {
    ErrorIf(i2 >= STat->ssp->DM[23], GetName(), "mu.L-sy.L invalid count");
    STat->ssp->dcf[i2++] = (short)DCoff[iOff++];
  }
  STat->ssp->DM[15] = (short)DCon[STat->ssp->DM[15]]; // sy.LO

  contents_changed = false;
}

//--------------------- End of ms_system.cpp ---------------------------
