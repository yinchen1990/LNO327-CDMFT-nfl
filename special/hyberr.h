#pragma once

/*
code	by	Rong-Qiang He (rqhe@ruc.edu.cn, RUC, China) date 2013 - 2017
*/

#include "specs.h"
#include "prmtr.h"
#include "green.h"

class HybErr {
public:
	const Prmtr& p;			// parameters
	//const ImGreen& hb;		// hybridization function
	const Int nw;			// nw = p.fit_num_omg
	const Int ndata;

	const VEC<ImGreen>& vhb;
	const Vec<MatReal>& vbs;

	VecReal vy;
	Vec<VecReal> vdyda;
	VecReal a_old;

	Int nbxorz;			// nb = p.nbath/4
	VecInt x;
	VecReal y;
	VecReal sig;
	Int mode;
	Real bw;

	Real regV_b;
	Real expect_err;

public:
	
	HybErr(const Prmtr& p_i, const VEC<ImGreen>& vhb_i, const Vec<MatReal>& vbs_i,Int nxz);

	VecInt get_i_spin_subl_reim(const Int& x) const;

	void get_f_and_pqrsxy_g(const VecInt& coef, const Vec<MatReal>& PRQ, const Cmplx& omg, MatCmplx& F, Vec<Mat<MatCmplx>>& PRQ_g) const;
	
	void get_all_value_grad_mrq(const VecReal& a);
	void get_f_and_pqxy_g_bs(const VecInt& coef, const Vec<MatReal>& PQ, MatReal& F, Vec<Mat<MatReal>>& PQ_g) const;
	void get_value_grad_bs(const VecInt coef1, const Vec<MatReal>& PQ1, const Int& x, const Vec<Int>& i_spin_subl_reim, Real& value, Vec<MatReal>& mat_g) const;

	Vec<MatReal> a2vmat(const VecReal& a);
	void hb_coefmat_idx(const Int& idx_spin, Vec<MatReal>& vmat, Vec<VecInt>& coef, Vec<Vec<MatReal>>& PRQ);
	VecReal get_dyda(const Vec<Mat<MatCmplx>>& CDE_g, const Int& i_subl, const Int& j_subl, const Int& reim);
	void get_hbydyda(const VecReal& a);
	void hb2term_idx(const Int& idx_spin, const MatCmplx& F1, Vec<Mat<MatCmplx>>& PRQ_g1, MatCmplx& F, Vec<Mat<MatCmplx>>& CDE_g) const;

	// return y = f(x; a);
	Real operator()(const Int x, const VecReal& a)
	{
		Real y(0.);
		VecReal dyda(a.size(), 0.);

		if (a[0] == a_old[0] && a[a.size() - 1] == a_old[a_old.size() - 1]) {
		}
		else {
			a_old = a;
			get_all_value_grad_mrq(a);
		}
		y = vy[x];
		dyda = vdyda[x];

		return y;
	}


	// return y = f(x; a) and dy/da
	void operator()(const Int x, const VecReal& a, Real& y, VecReal& dyda);
	// return relative_err = SQRT(chi_sqr)
	Real operator()(const VecReal& a) {
		VecReal fx(x.size());
		for_Int(i, 0, x.size()) {
			fx[i] = (*this)(x[i], a);
		}
		VecReal relative_dev = (fx - y) * INV(sig);
		return SQRT(DOT(relative_dev, relative_dev));
	}


	// return relative_err = SQRT(the curve part of chi_sqr)
	Real err_curve(const VecReal& a) {
		VecReal fx(2 * nw);
		for_Int(i, 0, 2 * nw) {
			fx[i] = (*this)(x[i], a);
		}
		VecReal y1 = y;
		VecReal y_tmp(y1.truncate(0, 2 * nw));
		VecReal sig1 = sig;
		VecReal sig_tmp(sig1.truncate(0, 2 * nw));
		VecReal relative_dev = (fx - y_tmp) * INV(sig_tmp);
		return SQRT(DOT(relative_dev, relative_dev));
	}

	// return relative_err = SQRT(the part of ose regularization)
	Real err_reg(const VecReal& a) {
		VecReal fx(nbxorz,0.);
		for_Idx(i,2*nw,2*nw+nbxorz){
			fx[i-2*nw] = (*this)(x[i], a);
		}
		VecReal y1 = y;
		VecReal y_tmp(y1.truncate(2*nw, 2*nw+nbxorz));
		VecReal sig1 = sig;
		VecReal sig_tmp(sig1.truncate(2*nw, 2*nw+nbxorz));
		VecReal relative_dev = (fx - y_tmp) * INV(sig_tmp);
		//WRN(NAV4(fx,y_tmp,sig_tmp,relative_dev));
		// VecReal a_tmp(a.truncate(8*nb,10*nb));
		//WRN(NAV3(a_tmp,SQRT(DOT(a_tmp,a_tmp)),SQRT(DOT(relative_dev , relative_dev))));
		return SQRT(DOT(relative_dev , relative_dev));
	}

	// return relative_err = SQRT(the part of bath sum rule)
	Real err_bsr(const VecReal& a) {
		VecReal fx(1,0.);
		for_Int(i, 2*nw+nbxorz, 2*nw+nbxorz+1) {
			fx[i - 2*nw-nbxorz] = (*this)(x[i], a);
		}
		VecReal y1 = y;
		VecReal y_tmp(y1.truncate(2*nw+nbxorz, 2*nw+nbxorz+1));
		VecReal sig1 = sig;
		VecReal sig_tmp(sig1.truncate(2*nw+nbxorz, 2*nw+nbxorz+1));
		VecReal relative_dev = (fx - y_tmp) * INV(sig_tmp);
		return SQRT(DOT(relative_dev, relative_dev));
	}

	void write_xysig(Int iter_cnt) const {
		OFS ofs(iox + "zic" + prefill0(iter_cnt, 3) + ".xysig.txt");
		using namespace std;
		ofs << setw(6) << "x" << "  " << setw(w_Real) << "y" << "  " << setw(w_Real) << "sig" << endl;
		ofs << iofmt("sci");
		for_Int(i, 0, x.size()) {
			ofs << setw(6) << x[i] << "  " << setw(w_Real) << y[i] << "  " << setw(w_Real) << sig[i] << endl;
		}
	}
};