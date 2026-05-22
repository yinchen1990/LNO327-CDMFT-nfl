#pragma once

/*

coded by Jia-Ming Wang (jmw@ruc.edu.cn, RUC, China) date 2022
*/

#include "specs.h"
#include "prmtr.h"
#include "model.h"
#include "green.h"
#include "hyberr.h"
#include "bath.h"
#include "impurity.h"
#include "norg.h"
#include "phy.h"
#include "occler.h"
// dpsc model

class DMFT {
public:
	const MyMpi& mm;
	Prmtr& p;
	const Model& mdl;
	Int iter_cnt;
	VecReal se_err;

	VEC<ImGreen> seloc_input;
    VEC<ImGreen> res_past;		//residual 
	
	Real p_n;				// partical number
	Real m_m;				// magnetic moment
	Real d_p;				// d-wave pairing
	Real p_p;				// p-wave pairing
	Real intra_x;				// intra-paring for x^2-y^2
	Real inter_x;				// inter-paring for x^2-y^2
	Real intra_z;				// intra-paring for z^2
	Real inter_z;				// inter-paring for z^2

	Real cffnAxupnAxdn;
	Real cffnAzupnAzdn;
	Real cffnAxnAz;
	Real SzAxSzBx;
	Real SzAzSzBz;
	Real SzAxSzAz;
	Real SzBxSzBz;
	Real SzAxSzBz;
	Real local_Sz2;

	Real c2v_bond_nx;
	Real c2v_antibond_nx;
	Real c2v_bond_nz;
	Real c2v_antibond_nz;


	// The iteration variable.
	ImGreen gfloc;			// if in mode = 0, the DMFT iteration on G (default).
	ImGreen seloc;				// if in mode = 1, the DMFT iteration on self-energy.
private:
	void auto_nooc(Str mode, const Impurity &imp);

	bool converged() const {
		const Real dev = DEV(se_err);
		if(se_err[se_err.size()-1] < 1.E-6) 	return true;
		else if(IFS("io/dmft.lock"))	return true;
		else return false; 
	}
	void append_se_err(Real err) {
		for_Int(i, 1, se_err.size()) {
			se_err[i - 1] = se_err[i];
		}
		se_err[se_err.size() - 1] = err;
	}

	void print_log_start(const Str& lbl, std::ostream& os = std::cout) const {
		using namespace std;
		os << iofmt("sci");

		os << setw(4) << "iter_cnt"
		<< "  " << setw(w_Real) << "se_err"
		<< "  " << setw(w_Real) << "p_n"
		<< "  " << setw(w_Real) << "cffnAxupnAxdn"
		<< "  " << setw(w_Real) << "cffnAzupnAzdn"
		<< "  " << setw(w_Real) << "cffnAxnAz"
		<< "  " << setw(w_Real) << "SzAxSzBx"
		<< "  " << setw(w_Real) << "SzAzSzBz"
		<< "  " << setw(w_Real) << "SzAxSzAz"
		<< "  " << setw(w_Real) << "SzBxSzBz"
		<< "  " << setw(w_Real) << "SzAxSzBz"
		<< "  " << setw(w_Real) << "local_Sz2"
		<< "  " << setw(w_Real) << "c2v_bond_nx"
		<< "  " << setw(w_Real) << "c2v_antibond_nx"
		<< "  " << setw(w_Real) << "c2v_bond_nz"
		<< "  " << setw(w_Real) << "c2v_antibond_nz"
		<< "  " << present()
		<< "  " << lbl << endl;
	}

	void print_log(const Str& lbl, std::ostream& os = std::cout) const {
		using namespace std;
		os << iofmt("sci");
		os << setw(4) << iter_cnt
			<< "  " << setw(w_Real) << se_err[se_err.size() - 1]
			<< "  " << setw(w_Real) << p_n
			<< "  " << setw(w_Real) << cffnAxupnAxdn
			<< "  " << setw(w_Real) << cffnAzupnAzdn
			<< "  " << setw(w_Real) << cffnAxnAz
			<< "  " << setw(w_Real) << SzAxSzBx
			<< "  " << setw(w_Real) << SzAzSzBz
			<< "  " << setw(w_Real) << SzAxSzAz
			<< "  " << setw(w_Real) << SzBxSzBz
			<< "  " << setw(w_Real) << SzAxSzBz
			<< "  " << setw(w_Real) << local_Sz2
			<< "  " << setw(w_Real) << c2v_bond_nx
			<< "  " << setw(w_Real) << c2v_antibond_nx
			<< "  " << setw(w_Real) << c2v_bond_nz
			<< "  " << setw(w_Real) << c2v_antibond_nz
			// << "  " << setw(w_Real) << mdl.epsd
			// << "  " << setw(w_Real) << mdl.epsp
			<< "  " << present()
			<< "  " << lbl << endl;
	}
	void log(const Str& lbl) {
		if (mm) {
			print_log(lbl);
			OFS ofs(p.ofx + ".log.txt", std::ios::app);
			print_log(lbl, ofs);
			ofs.close();
		}
	}
	ImGreen find_hb(const ImGreen& g0eff_inv) const;
	
    void rotate_lattice_model_g(Green &g) const;
    void anti_rotate_lattice_model_g(Green &g) const;

	void rotate_impurity_model_g(Green &g) const;
	void anti_rotate_impurity_model_g(Green &g) const;

    void update_phy();
    MatCmplx find_dk(Real kx, Real ky);
    MatCmplx find_pk(Real kx, Real ky);
    void save_the_backup(Bath &bth, NORG &solver, Int iter_cnt = 999);
	void shift_norg_restrain(){p.change_the_norg_restrain_and_div(p.stage2_restrain,  p.stage2_control);}
	/*
	void norg_up_date_h0_with_solve_mutable(const MatReal& h0_i, NORG& stage1_norg, NORG& stage2_norg){
		stage1_norg.up_date_h0_to_solve(h0_i);		stage2_norg.uormat = stage1_norg.uormat;
		stage2_norg.up_date_h0_to_solve(h0_i, 0);	stage1_norg.uormat = stage2_norg.uormat;
	}
	*/
	void pulay_mixing(const ImGreen& seimp);
	Real dot(const ImGreen &r1, const ImGreen &r2){
   	 	Real t(0.);
    	for_Int(i, 0, r1.g.size()) {
        	for_Int(row, 0, r1.g[i].nrows()) {
        	    for_Int(col, 0, r1.g[i].ncols()) {
            	    t += r1[i][row][col].real() * r2[i][row][col].real() + r1[i][row][col].imag() * r2[i][row][col].imag();
            	}
        	}
    	}
    	return t;
	}
    void akomg(const ReGreen &se_re);

  public:
    DMFT(const MyMpi& mm_i,Prmtr& prmtr_i, const Model& mdl_i);
};
