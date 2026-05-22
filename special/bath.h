#pragma once

/*
coded by Rong-Qiang He (rqhe@ruc.edu.cn, RUC, China)
date 2021-02-19
*/

#include "specs.h"
#include "prmtr.h"
#include "green.h"
#include "hyberr.h"

class Bath {
public:
	const MyMpi& mm;
	const Prmtr& p;			// parameters
	Int nb;			// number of bath sites
	Int nbx;
	Int nbz;
	UURandomSFMT uur;

	Vec<MatReal> fvb; //theta, theta_s, d, d_s, e, e_s;

private:

	VecReal next_initial_fitting_parameters(const VecReal& a0, const Int& ntry_fine, Int& itry);

	void perturb(VecReal& a, Real amplitude, Real exponent) {
		for_Int(i, 0, a.size()) {
			Real ra = uur() - 0.5;
			Real re = uur() - 0.5;
			a[i] = a[i] * (1. + amplitude * ra) + SIGN(std::pow(10., (8 * ABS(re) - exponent)), a[i]);
		}
	}

public:
	// Bath(const MyMpi& mm_i, const Prmtr& prmtr_i);

	Bath(const MyMpi& mm_i, const Prmtr& prmtr_i);
	void number_bath_fit(const ImGreen& hb_i, Int iter);
	VecReal number_bath_fit_part(const VEC<ImGreen>& vhb_i, const Vec<MatReal>& vbs_i, VecReal a_mrq, Int iter, Int index);

	ImGreen generate_fit_hb();
	std::tuple<Real, VecReal, Int> bath_fit_number_contest(const VecReal& a0, Int n, const VEC<ImGreen>& vhb_i, const Vec<MatReal>& vbs_i);
	void hb2vhb(const ImGreen& hb, VEC<ImGreen>& vhb1, VEC<ImGreen>& vhb2, VEC<ImGreen>& vhb3, VEC<ImGreen>& vhb4, VEC<ImGreen>& vhb5, VEC<ImGreen>& vhb6, VEC<ImGreen>& vhb7, VEC<ImGreen>& vhb8);
	void generate_vbs(Vec<MatReal>& vbs1, Vec<MatReal>& vbs2, Vec<MatReal>& vbs3, Vec<MatReal>& vbs4, Vec<MatReal>& vbs5, Vec<MatReal>& vbs6, Vec<MatReal>& vbs7, Vec<MatReal>& vbs8);
	//MatReal toirrmat(const MatReal& ori, const Int& irr_idx, const Int& nrows, const Int& ncols);
	void fvb_init();
	void fvb_uur();
	MatReal mat_uur(const Int& nrows, const Int& ncols);
	VecReal vec_uur(const Int& n);
	VecReal fvb2arr(const Vec<MatReal>& fvb, const Int& irr_idx);
	Vec<MatReal> allarr2fvb(const VecReal& arr1, const VecReal& arr2, const VecReal& arr3, const VecReal& arr4, const VecReal& arr5, const VecReal& arr6, const VecReal& arr7, const VecReal& arr8);
	Vec<MatReal> arr2fvb(const VecReal& arr1,const VecReal& arr2);
	//MatReal udmat(const MatReal& mat_up, const MatReal& mat_down);
	//MatReal lrmat(const MatReal& mat_left, const MatReal& mat_right);
	MatReal matVtomatVfit(const MatReal& matV);
	MatReal matVfittomatV(const MatReal& matVfit);
	MatReal matEtomatEfit(const MatReal& matE);
	MatReal matEfittomatE(const MatReal& matEfit);

	void bth_write_fvb(Int iter_cnt) const;
	Vec<MatReal> bth_read_fvb(const Str& file) const;
	void bth_get_fvb(ImGreen& hb,Int iter_cnt,Str& file,Int fitorread);
};

