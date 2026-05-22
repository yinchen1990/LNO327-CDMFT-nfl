/*
code	by	Rong-Qiang He (rqhe@ruc.edu.cn, RUC, China) date 2013 - 2017
*/
#include "hyberr.h"


HybErr::HybErr(const Prmtr& p_i, const VEC<ImGreen>& vhb_i, const Vec<MatReal>& vbs_i,Int nxz) :
	p(p_i), vhb(vhb_i), nw(p.fit_num_omg), nbxorz(nxz), vbs(vbs_i), ndata(2* p.fit_num_omg+nxz+1),
	x(ndata), y(ndata), sig(ndata),bw(0.125 * p.max_omg),regV_b(1E-3),expect_err(std::pow(10, -(2*nxz) / 4))
{
	// curve
    Int rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    if (x.size() > 0) {
        VecReal mag_real(vhb.size(), 0.);
		VecReal mag_imag(vhb.size(), 0.);
		VecReal wght(2 * vhb.size() * nw, 0.);

		for_Int(i, 0, vhb.size()) {
			for_Int(n, 0, nw) {
				x[i * 2 * nw + n] = i * 2 * nw + n;
				y[i * 2 * nw + n] = real(vhb[i][n][0][0]);
				mag_real[i] += SQR(y[i * 2 * nw + n]);
				x[i * 2 * nw + nw + n] = i * 2 * nw + nw + n;
				y[i * 2 * nw + nw + n] = imag(vhb[i][n][0][0]);
				mag_imag[i] += SQR(y[i * 2 * nw + nw + n]);
				//wght[i * 2 * nw + n] = wght[i * 2 * nw + nw + n] = 1;
				wght[i * 2 * nw + n] = wght[i * 2 * nw + nw + n] = std::pow(p.Imomg(n) + 2., -2.);
			}
			mag_real[i] = SQRT(1 + mag_real[i] / nw);
			mag_imag[i] = SQRT(1 + mag_imag[i] / nw);
		}

		wght *= INV(SUM(wght));

		for_Int(i, 0, vhb.size()) {
			for_Int(n, 0, nw) {
				sig[i * 2 * nw + n] = mag_real[i] / SQRT(wght[i * 2 * nw + n]);
				sig[i * 2 * nw + nw + n] = mag_imag[i] / SQRT(wght[i * 2 * nw + nw + n]);
				//sig[i * 2 * nw + n] = 1000000000000000000000;
				//sig[i * 2 * nw + nw + n] = 1000000000000000000000;
			}
		}
    }

    // the part of ose regularization
	if (x.size() > 2 * nw) {
		for_Idx(i,0,nbxorz){
//			WRN("10");
			x[i+2*nw] = i+2*nw;
			y[i+2*nw] = 0.;
			//sig[i+32*nw] = std::pow(4*256 * p.fit_max_omg, 2);  //Change to the part of ose regularization
			//sig[i + 8 * nw] = std::pow(10, 6+(nb-4)/11)*sqrt(nb/4) * 4*(bw);
			//sig[i + 8 * nw] = std::pow(10, nb/4)*sqrt(nb/4);
			sig[i + 2 * nw] = std::pow(10, 14+(2*nbxorz/4-4)/11)*sqrt(2*(2*nbxorz)) * 4*(bw);
			//WRN("11");
		}
	}

	// the part of bath sum rule
	if (x.size() > 2 * nw+nbxorz) {
		for_Int(i, 0, 1) {
			for_Int(j, 0, 1) {
				x[2 * nw+nbxorz + i * 1 + j] = 2 * nw+nbxorz + i * 1 + j;
				y[2 * nw+nbxorz + i * 1 + j] = vbs[i][j / 2][j % 2];
				// sig[32 * nw + 2*nb + i * 4 + j] = 1000 *sqrt(16)* (1 + abs(vbs[i][j / 2][j % 2]));
				sig[2 * nw+nbxorz + i * 1 + j] = std::pow(10, 8+(2*nbxorz) / 11) * sqrt(4) * (1 + abs(vbs[i][j / 2][j % 2]));
			}
		}
	}
	vy.reset(ndata, 0.);
	vdyda.reset(ndata);
	a_old.reset(2*nbxorz, 0.);
}

void HybErr::operator()(const Int x, const VecReal& a, Real& y, VecReal& dyda)
{
	if (a[0] == a_old[0] && a[a.size() - 1] == a_old[a_old.size() - 1]) {
	}
	else {
		a_old = a;
		get_all_value_grad_mrq(a);
	}
	y = vy[x];
	dyda = vdyda[x];
}


void HybErr::get_f_and_pqrsxy_g(const VecInt& coef, const Vec<MatReal>& PRQ, const Cmplx& omg, MatCmplx& F, Vec<Mat<MatCmplx>>& PRQ_g) const
{
	const MatReal& P = PRQ[0];
	const MatReal& R = PRQ[1];
	const MatReal& Q = PRQ[2];

	const Real& a = coef[0];
	const Real& b = coef[1];
	const Real& c = coef[2];

	Idx PQ_nrows = P.nrows();
	Idx PQ_ncols = P.ncols();
	const Cmplx c0 = cmplx(0.);
	Mat<MatCmplx> P_g(PQ_nrows, PQ_nrows, MatCmplx(P.nrows(), Q.ncols(), c0));
	Mat<MatCmplx> Q_g(PQ_nrows, PQ_nrows, MatCmplx(P.nrows(), Q.ncols(), c0));

	VecCmplx diagrs = cmplx(b * R.diagonal());
	VecCmplx wrs_inv = INV(VecCmplx(R.nrows(), omg) - diagrs);
	MatReal wrs_inv_re = dmat(real(wrs_inv));
	MatReal wrs_inv_im = dmat(imag(wrs_inv));
	for_Idx(i, 0, PQ_nrows) {
		for_Idx(j, 0, PQ_ncols) {
			MatReal PQ_gij(PQ_nrows, PQ_ncols, 0.);
			PQ_gij[i][j] = 1.;
			MatCmplx P_gij = cmplx((a * PQ_gij) * wrs_inv_re * (c*Q).ct(),
				(a * PQ_gij) * wrs_inv_im * (c*Q).ct());
			MatCmplx Q_gij = cmplx((a * P) * wrs_inv_re * (c * PQ_gij).ct(),
				(a * P) * wrs_inv_im * (c * PQ_gij).ct());
			for_Idx(k, 0, PQ_nrows) {
				for_Idx(l, 0, PQ_nrows) {
					P_g[k][l][i][j] = P_gij[k][l];
					Q_g[k][l][i][j] = Q_gij[k][l];
				}
			}
		}
	}
	F = cmplx((a * P) * wrs_inv_re * (c * Q).ct(),(a * P) * wrs_inv_im * (c * Q).ct());

	Idx R_nrows = R.nrows();
	Idx R_ncols = R.ncols();
	Mat<MatCmplx> R_g(PQ_nrows, PQ_nrows, MatCmplx(R_nrows, R_nrows, c0));
	VecCmplx wrs_inv2 = INV((VecCmplx(R.nrows(), omg) - diagrs)*(VecCmplx(R.nrows(), omg) - diagrs));
	MatReal wrs_inv2re = dmat(real(wrs_inv2));
	MatReal wrs_inv2im = dmat(imag(wrs_inv2));
	for_Idx(i, 0, R_nrows) {
		MatReal RR_gii(R_nrows, R_ncols, 0.);
		RR_gii[i][i] = 1.;
		MatCmplx R_gii = cmplx((a * P) * wrs_inv2re * (b * RR_gii) * (c * Q).ct(),
			(a * P) * wrs_inv2im * (b * RR_gii) * (c * Q).ct());
		for_Idx(k, 0, PQ_nrows) {
			for_Idx(l, 0, PQ_nrows) {
				R_g[k][l][i][i] = R_gii[k][l];
			}
		}
	}

	PRQ_g[0] = P_g;
	PRQ_g[1] = R_g;
	PRQ_g[2] = Q_g;
}


VecInt HybErr::get_i_spin_subl_reim(const Int& x) const
{
	VecInt i_spin_subl_reim(5);
	Int idx_spin, i_subl, j_subl, reim;
	if (x < 2 * nw) {
		i_spin_subl_reim[4] = 0;
		Int k = x / (2 * nw);
		idx_spin = 0;
		Int reim = (x - 2 * k * nw) / nw;

		i_subl = k / 2;
		j_subl = k % 2;
	}
	else if ((x >= 2 * nw) && (x < 2 * nw + nbxorz)) {
		i_spin_subl_reim[4] = 1;
		idx_spin = -1;
		i_subl = -1;
		j_subl = -1;
		reim = -1;
	}
	else if ((x >= 2 * nw + nbxorz) && (x < 2 * nw + nbxorz+1)) {
		i_spin_subl_reim[4] = 2;
		Int k = (x - 2 * nw - nbxorz);
		idx_spin = 0;
		reim = 0;
		i_subl = k / 2;
		j_subl = k % 2;
	}
	i_spin_subl_reim[0] = idx_spin;
	i_spin_subl_reim[1] = i_subl;
	i_spin_subl_reim[2] = j_subl;
	i_spin_subl_reim[3] = reim;

	return i_spin_subl_reim;
}

void HybErr::get_f_and_pqxy_g_bs(const VecInt& coef, const Vec<MatReal>& PQ, MatReal& F, Vec<Mat<MatReal>>& PQ_g) const
{
	const MatReal& P = PQ[0];
	const MatReal& Q = PQ[1];

	const Real& a = coef[0];
	const Real& b = coef[1];

	Idx PQ_nrows = P.nrows();
	Idx PQ_ncols = P.ncols();
	Mat<MatReal> P_gbsr(PQ_nrows, PQ_nrows, MatReal(P.nrows(), Q.ncols(), 0.));
	Mat<MatReal> Q_gbsr(PQ_nrows, PQ_nrows, MatReal(P.nrows(), Q.ncols(), 0.));

	for_Idx(i, 0, PQ_nrows)
	{
		for_Idx(j, 0, PQ_ncols)
		{
			MatReal PQ_g_ij(PQ_nrows, PQ_ncols, 0.);
			PQ_g_ij[i][j] = 1.;
			MatReal P_gbsrij = (a * PQ_g_ij) * (b * Q).ct();
			MatReal Q_gbsrij = (a * P) * (b * PQ_g_ij).ct();
			for_Idx(k, 0, PQ_nrows) {
				for_Idx(l, 0, PQ_nrows) {
					P_gbsr[k][l][i][j] = P_gbsrij[k][l];
					Q_gbsr[k][l][i][j] = Q_gbsrij[k][l];
				}
			}
		}
	}
	F = (a * P) * (b * Q).ct();

	PQ_g[0] = P_gbsr;
	PQ_g[1] = Q_gbsr;
}

void HybErr::get_value_grad_bs(const VecInt coef1, const Vec<MatReal>& PQ1, const Int& x, const Vec<Int>& i_spin_subl_reim, Real& value, Vec<MatReal>& mat_g) const
{
	Int idx_spin = i_spin_subl_reim[0];
	Int i_subl = i_spin_subl_reim[1];
	Int j_subl = i_spin_subl_reim[2];
	Int reim = i_spin_subl_reim[3];
	MatReal F, F1;
	Vec<Mat<MatReal>> mat_g1(2);
	Mat<MatReal> V_g;
	get_f_and_pqxy_g_bs(coef1, PQ1, F1, mat_g1);

	Mat<MatReal>& P_g1 = mat_g1[0];
	Mat<MatReal>& Q_g1 = mat_g1[1];

	F = F1;
	if (idx_spin == 0)
	{
		V_g = P_g1 + Q_g1;
	}
	
	if (reim == 0)
	{
		value = F[i_subl][j_subl];
		mat_g[0] = V_g[i_subl][j_subl];
	}
}

void HybErr::hb2term_idx(const Int& idx_spin, const MatCmplx& F1, Vec<Mat<MatCmplx>>& PRQ_g1, MatCmplx& F, Vec<Mat<MatCmplx>>& CDE_g) const
{
	Mat<MatCmplx>& P_g1 = PRQ_g1[0];
	Mat<MatCmplx>& R_g1 = PRQ_g1[1];
	Mat<MatCmplx>& Q_g1 = PRQ_g1[2];

	Mat<MatCmplx> V_g, E_g;

	F = F1;
	if (idx_spin == 0) {
		V_g = P_g1 + Q_g1;
	}
	E_g = R_g1;

	CDE_g[0] = V_g;
	CDE_g[1] = E_g;
}


Vec<MatReal> HybErr::a2vmat(const VecReal& a)
{
	Int n = a.size() / 2;
	Vec<MatReal> vmat(2);
	vmat[0] = a.truncate(0, n).mat(1, n); //v
	vmat[1] = dmat(a.truncate(n, 2 * n)); //e
	return vmat;
}

void HybErr::hb_coefmat_idx(const Int& idx_spin, Vec<MatReal>& vmat, Vec<VecInt>& coef, Vec<Vec<MatReal>>& PRQ)
{
	MatReal& V = vmat[0];
	MatReal& E = vmat[1];


	if (idx_spin == 0) {
		coef[0] = { 1,1,1 };
		PRQ[0] = { V,E,V }; //v,e,v
	}
}

//CDE_g:{v, e}
VecReal HybErr::get_dyda(const Vec<Mat<MatCmplx>>& CDE_g, const Int& i_subl, const Int& j_subl, const Int& reim)
{
	VecReal grad(2 * nbxorz);
	VecReal t;
	if (reim == 0) {
		for_Idx(k, 0, 1) {
			t.sm(1 * nbxorz, grad.p()) = real(CDE_g[k][i_subl][j_subl]).vec();
		}
		for_Idx(k, 1, 2) {
			t.sm(nbxorz, grad.p() + nbxorz) = real(CDE_g[k][i_subl][j_subl]).diagonal();
		}
	}
	else if (reim == 1) {
		for_Idx(k, 0, 1) {
			t.sm(1 * nbxorz, grad.p()) = imag(CDE_g[k][i_subl][j_subl]).vec();
		}
		for_Idx(k, 1, 2) {
			t.sm(nbxorz, grad.p() + nbxorz) = imag(CDE_g[k][i_subl][j_subl]).diagonal();
		}
	}
	return grad;
}

void HybErr::get_hbydyda(const VecReal& a)
{
	Vec<MatReal> vmat = a2vmat(a);
	for_Int(i, 0, 1) {
		for_Int(j, 0, nw) {
			Int x = 2 * i * nw + j;
			VecInt i_spin_subl_reim=get_i_spin_subl_reim(x);
			MatCmplx value;
			Vec<Mat<MatCmplx>> CDE_g(2);
			Vec<VecInt> coef(1);
			Vec<Vec<MatReal>> PRQ(1);
			hb_coefmat_idx(i_spin_subl_reim[0], vmat, coef, PRQ);
			const Cmplx iomgn = p.Imz(x % nw);
			MatCmplx F1;
			Vec<Mat<MatCmplx>> PRQ_g1(3);
			get_f_and_pqrsxy_g(coef[0], PRQ[0], iomgn, F1, PRQ_g1);
			hb2term_idx(i_spin_subl_reim[0], F1, PRQ_g1, value, CDE_g);

			for_Int(k, 0, 2) {
				if (k % 2 == 0) {
					vy[2 * i * nw + k * nw + j] = real(value[(k / 2) / 2][(k / 2) % 2]);
					vdyda[2 * i * nw + k * nw + j] = get_dyda(CDE_g, (k / 2) / 2, (k / 2) % 2, 0);
				}
				else {
					vy[2 * i * nw + k * nw + j] = imag(value[(k / 2) / 2][(k / 2) % 2]);
					vdyda[2 * i * nw + k * nw + j] = get_dyda(CDE_g, (k / 2) / 2, (k / 2) % 2, 1);
				}
			}
		}
	}
}

void HybErr::get_all_value_grad_mrq(const VecReal& a)
{
	get_hbydyda(a);
	
	Int n=nbxorz;
	VecReal g_reg(2 * nbxorz,0.);
	for_Idx(i, 0, n)
	{
		/*
		vy[8 * nw + i] = expect_err * std::pow(bw, -6) * std::pow(a[2 * nb /4 + i], 6);
		vdyda[8*nw+i]=g_reg;
		vdyda[8 * nw + i][2 * nb/4 + i] = expect_err * std::pow(bw, -6) * 6 * std::pow(a[2 * nb /4 + i], 5);
		*/
		vy[2 * nw + i] = a[1 * nbxorz + i] * std::exp(0.5 * std::pow(a[1 * nbxorz + i] / (bw), 2));
		vdyda[2*nw+i]=g_reg;
		vdyda[2 * nw + i][1 * nbxorz + i] = std::exp(0.5 * std::pow(a[1 * nbxorz + i] / (bw), 2)) * (1 + std::pow(a[1 * nbxorz + i] / bw, 2));
	}
	
	for_Int(x, 2 * nw + nbxorz, 2 * nw + nbxorz+1)
	{
		VecInt i_spin_subl_reim(get_i_spin_subl_reim(x));

		Int idx_spin = i_spin_subl_reim[0];
		Int i_subl = i_spin_subl_reim[1];
		Int j_subl = i_spin_subl_reim[2];
		Int reim = i_spin_subl_reim[3];

		Int hbregbsr = i_spin_subl_reim[4];

		MatReal V_g_bsr(1, n, 0.);
		MatReal E_g_bsr(n, n, 0.);

		MatReal V_bsr(1, n, 0.);
		MatReal E_bsr(n, n, 0.);

		Int n = a.size() / 2;
		V_bsr = a.truncate(0, 1 * n).mat(1, n); //v
		E_bsr = dmat(a.truncate(1 * n, 2 * n)); //e

		Vec<MatReal> CD_g_bsr(2);
		VecInt coef1(2, 0.);
		Vec<MatReal> PQ1(2);
		if (idx_spin == 0)
		{
			coef1 = { 1, 1 };
			PQ1 = { V_bsr, V_bsr };
		}
		Real value;
		get_value_grad_bs(coef1, PQ1, x, i_spin_subl_reim, value, CD_g_bsr);
		V_g_bsr = CD_g_bsr[0];

		vy[x] = value;
		VecReal grad_bsr(2 * nbxorz);
		VecReal t_bsr;
		t_bsr.sm(1 * nbxorz, grad_bsr.p()) = V_g_bsr.vec();
		t_bsr.sm(nbxorz, grad_bsr.p() + 1 * nbxorz) = E_g_bsr.diagonal();

		vdyda[x] = grad_bsr;
	}
}