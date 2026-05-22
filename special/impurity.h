#pragma once

/*
coded by Rong-Qiang He (rqhe@ruc.edu.cn, RUC, China)
date 2021-02-25
*/

#include "specs.h"
#include "prmtr.h"
#include "green.h"
#include "bath.h"
#include "model.h"

// tensor V_{ijkl} = i * n^3 + j * n^2 + k * n + l
typedef std::pair<MatReal, VecReal> Impdata;
class Impurity
{
private:
public:
  const MyMpi &mm; // parameters
  const Prmtr &p;  // parameters
  const Bath &bth;
  const Model &mdl;

  const Int ni; // number of impurity
  const Int ns; // number of sites,ns=ni+nb
  const Int nb; // number of bath sites
  const Int nbx; //p.nxbath/2
  const Int nbz; //p.nzbath/2
  
  MatReal V;
  MatReal E;
  MatReal h0; // hopping factors
  public:
	Impdata impH;				// The impurity H construction data
private:
  // hopping  factors;when bath parameters is unusual,we just need to modify bath.hop()
  void set_factor();
  //interaction  factors
  VecReal set_interaction();
  void find_ve();
  void sort_v_and_e();
  
public:
  Impurity(const MyMpi &mm_i, const Prmtr &prmtr_i, const Bath &bth_i, const Model &mdl, const Str &file = empty_str);
  void find_g0(Green &g0) const;
  void find_hb(Green &hb) const;
//  void find_ve_for_test();
  void update();
  // From U(n_up n_dn) to the U(n_up - 0.5)(n_dw - 0.5)	
  void modify_Impdata_for_half_fill(Impdata& impH_i);
  void save() const;
};
