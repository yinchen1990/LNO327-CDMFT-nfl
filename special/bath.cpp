#include "bath.h"

Bath::Bath(const MyMpi& mm_i, const Prmtr& prmtr_i) :mm(mm_i), p(prmtr_i), uur(mm.id())
{
	// make random seed output together
	{ SLEEP(1); mm.barrier(); }

	nb = p.nbath;  //nb/4=15
	nbx = p.nxbath/2;
	nbz = p.nzbath/2;
	//nb=p.nbath/2; //4*2n=p.nbath, 4*n=p.nbath/2=nb, nb=60, n=15; the division by 2 in p.nbath/2 corresponds to two irreducible representations
	fvb_init();
	fvb_uur();
}

void Bath::number_bath_fit(const ImGreen& hb_i, Int iter)
{
	VEC<ImGreen> vhb1;
	VEC<ImGreen> vhb2;
	VEC<ImGreen> vhb3;
	VEC<ImGreen> vhb4;
	VEC<ImGreen> vhb5;
	VEC<ImGreen> vhb6;
	VEC<ImGreen> vhb7;
	VEC<ImGreen> vhb8;
	Vec<MatReal> vbs1(1);
	Vec<MatReal> vbs2(1);
	Vec<MatReal> vbs3(1);
	Vec<MatReal> vbs4(1);
	Vec<MatReal> vbs5(1);
	Vec<MatReal> vbs6(1);
	Vec<MatReal> vbs7(1);
	Vec<MatReal> vbs8(1);
	hb2vhb(hb_i, vhb1, vhb2, vhb3, vhb4, vhb5, vhb6, vhb7, vhb8);  

	if(mm) WRN(NAV8(vhb1[0][0],vhb2[0][0],vhb3[0][0],vhb4[0][0],vhb5[0][0],vhb6[0][0],vhb7[0][0],vhb8[0][0]));

	generate_vbs(vbs1, vbs2, vbs3, vbs4, vbs5, vbs6, vbs7, vbs8);
	/*
	Reading the fitted bath parameters from the previous DMFT iteration is not strictly necessary,
	because fvb is a member variable of Bath: the fitted fvb from the last iteration is carried over
	as the initial value for the current iteration's fit.
	Random initialization of fvb only happens on the very first DMFT iteration when no initial fvb.txt is found;
	all subsequent iterations start from the previously fitted values.
	*/
	Int t=0;
	if(iter>0){
		Int t=iter-1;
	}else if(iter==0){
	}
	Str str="bi/"+STR(t)+".fvb.txt";
	IFS ifs(str); 	
	if (ifs){
		fvb=bth_read_fvb(str);
	}

	VecReal a_start1(fvb2arr(fvb, 0));
	VecReal a_start2(fvb2arr(fvb, 1));
	VecReal a_start3(fvb2arr(fvb, 2));
	VecReal a_start4(fvb2arr(fvb, 3));
	VecReal a_start5(fvb2arr(fvb, 4));
	VecReal a_start6(fvb2arr(fvb, 5));
	VecReal a_start7(fvb2arr(fvb, 6));
	VecReal a_start8(fvb2arr(fvb, 7));

	a_start5=a_start1;
	a_start6=a_start2;
	a_start7=a_start3;
	a_start8=a_start4;
	
	VecReal a_end1(number_bath_fit_part(vhb1, vbs1, a_start1, iter, 0));
	VecReal a_end2(number_bath_fit_part(vhb2, vbs2, a_start2, iter, 1));
	VecReal a_end3(number_bath_fit_part(vhb3, vbs3, a_start3, iter, 2));
	VecReal a_end4(number_bath_fit_part(vhb4, vbs4, a_start4, iter, 3));
	//VecReal a_end5(number_bath_fit_part(vhb5, vbs5, a_start5, iter, 4));
	//VecReal a_end6(number_bath_fit_part(vhb6, vbs6, a_start6, iter, 5));
	//VecReal a_end7(number_bath_fit_part(vhb7, vbs7, a_start7, iter, 6));
	//VecReal a_end8(number_bath_fit_part(vhb8, vbs8, a_start8, iter, 7));

	VecReal a_end5=a_end1;
	VecReal a_end6=a_end2;
	VecReal a_end7=a_end3;
	VecReal a_end8=a_end4;
	
	fvb = allarr2fvb(a_end1, a_end2, a_end3, a_end4, a_end5, a_end6, a_end7, a_end8);
	// if (mm) for_Idx(i, 0, 6) WRN(NAV2(i, fvb[i]));
	if (mm) bth_write_fvb(iter);

	ImGreen hb_c2fit=generate_fit_hb();                         
	if (mm) hb_c2fit.write("hb_c2vfit", iter);
}

VecReal Bath::number_bath_fit_part(const VEC<ImGreen>& vhb_i, const Vec<MatReal>& vbs_i, VecReal a_mrq, Int iter, Int index)
{
	Real err;
	VecReal a;
	Int nmin;

	std::tie(err, a, nmin) = bath_fit_number_contest(a_mrq, a_mrq.size(), vhb_i, vbs_i);

	if (mm)
	{
		HybErr hyberr(p, vhb_i, vbs_i,a_mrq.size()/2);

		Real err = hyberr(a);
		Real err_crv = hyberr.err_curve(a);

		Real err_reg = hyberr.err_reg(a);
		//Real err_reg = 1;

		Real err_bsr = hyberr.err_bsr(a);
		//Real err_bsr = 1;

		Real a_norm = a.norm();

		using namespace std;
		cout << setw(4) << iter << "  " << NAV6(nmin, err, err_crv, err_reg, err_bsr, a_norm) << "  " << present() << endl;
	}


	return a;
}

std::tuple<Real, VecReal, Int> Bath::bath_fit_number_contest(const VecReal& a0, Int n, const VEC<ImGreen>& vhb_i, const Vec<MatReal>& vbs_i)
{

	HybErr hyberr(p, vhb_i, vbs_i,n/2);
	const Int np = a0.size();
	const Int ntry_fine = MAX(16, mm.np() - 1);
	Int ntry = 20 * (mm.np() - 1);
	//const Int ntry = MAX(12 * ntry_fine, 512);
	//const Int ntry = 3*(mm.np()-1);
	//const Int ntry = mm.np()-1;
	//const Int ntry = 1;
	//const Real tol = SQR(MIN(1.e-8, std::pow(10, -5 - ((nb / 4 + 1) / 2)))); //add 6 bath,add 10^-1
	const Real tol = SQR(MIN(1.e-6, std::pow(10, -5 - (n / 2)/4)));
	Int nmin = 0;		// number of fittings reaching the minimum
	MPI_Status status;
	VecReal a(np);
	VecReal a_optm = a0;

	Real err_optm = hyberr(a_optm);
	MatReal ma(ntry,np,0.);
	VecReal ma_err(ntry);

	Int ntimes = 1;
	Int ntime = 0;
	Int itmax = 0;
	Int ndone = 0;

	while(ntime<ntimes){
		if (ntime == 0) {
			ntry = ntry;
			itmax = 2000;
			ndone = 2000;
		}
		else if (ntime == 1)
		{
			ntry = (mm.np() - 1);
			itmax = 150;
			ndone = 4;
		}

		if (mm) {
			Int ntot = ntry;
			//		Int ntot = 2;
			Int nsnd = 0;
			Int nrcv = 0;
			Int nfst = 1;
			Int itry = 0;
			while (nrcv < ntot) {
				if (nfst < mm.np()) {
					if (nsnd < ntot) {
						if(ntime==0){
							a = next_initial_fitting_parameters(a0, ntry_fine, itry);
						}else if(ntime==1){
							a = ma[itry];
							++itry;
						}
						
						//WRN("nsnd");
						mm.Send(a, nfst, 1);
						++nsnd;
					}
					else {
						mm.Send(a, nfst, 0);
					}
					++nfst;
				}
				else {
					mm.Recv(a, status);
					
	//				WRN(NAV(nrcv));
					Int sndr = status.MPI_SOURCE;
					Real err = hyberr(a);
					if(ntime==0){
						ma[nrcv] = a;
						ma_err[nrcv] = err;
					}
					++nrcv;
					if (false) {
						Real err_crv = hyberr.err_curve(a);
						//Real err_crv = 1.;
						Real err_reg = hyberr.err_reg(a);
						//Real err_reg = 1.;
						Real err_bsr = hyberr.err_bsr(a);
						//Real err_bsr = 1.;
						Real a_norm = a.norm();
						WRN(NAV5(sndr, ntot, nsnd, nrcv, itry) + ", " + NAV6(err_optm, err, err_crv, err_reg,err_bsr, a_norm));
					}
					if (err_optm - sqrt(tol) > err) { nmin = 0; }
					if (err_optm > err) { a_optm = a; err_optm = err; }
					nmin += err - err_optm < sqrt(tol);

					if (nsnd < ntot) {
						if(ntime==0){
							a = next_initial_fitting_parameters(a0, ntry_fine, itry);
						}else if(ntime==1){
							a = ma[itry];
							++itry;
						}
						mm.Send(a, sndr, 1);
						++nsnd;
					}
					else {
						mm.Send(a, sndr, 0);
					}
				}
			}
			if(ntime==0){
				// WRN(NAV2(ma_err,ma));
				slctsort(ma_err,ma);
				// WRN(NAV2(ma_err,ma));
			}

			++ntime;
		}
		else {
			while (true) {
				mm.Recv(a, status, mm.ms());
				if (status.MPI_TAG == 0) break;
				// WRN(NAV2(itmax,ndone));
				FitMrq<HybErr> mrq(hyberr.x, hyberr.y, hyberr.sig, a, hyberr, tol, itmax, ndone);
				Int mrq_fit_info = mrq.fit();
				mm.Send(mrq.a, mm.ms(), 1);
			}
			++ntime;
		}
	}
	
	mm.Bcast(err_optm);
	mm.Bcast(a_optm);
	mm.Bcast(nmin);

	return std::make_tuple(err_optm, a_optm, nmin);
}


VecReal Bath::next_initial_fitting_parameters(const VecReal& a0, const Int& ntry_fine, Int& itry)
{
	VecReal a = a0;
	++itry;
	if (itry == 1) {
	}
	else if (itry <= ntry_fine) {
		perturb(a, 0.2, 12);
	}
	else if (itry <= ntry_fine * 2) {
		perturb(a, 0.4, 8);
	}
	else if (itry <= ntry_fine * 4) {
		perturb(a, 1.0, 16);
	}
	else {
		Real exponent = 4.;
		for_Int(i, 0, a.size()) {
			Real re = uur() - 0.5;
			a[i] = SIGN(std::pow(10., (8 * ABS(re) - exponent)), a[i]);
		}
	}
	return a;
}

ImGreen Bath::generate_fit_hb()
{
	/*
	MatReal theta(udmat(lrmat(fvb[0] + fvb[1], -fvb[2] + fvb[3]), lrmat(-fvb[2] - fvb[3], -fvb[0] + fvb[1])));
	MatReal e(direct_sum(fvb[4] + fvb[5], -fvb[4] + fvb[5]));
	ImGreen hb(8, p);
	for_Int(n, 0, p.num_omg) {
		MatCmplx omega = dmat(nb, p.Imz(n));
		hb[n] = cmplx(theta) * (dmat(INV((omega - cmplx(e)).diagonal()))) * ((cmplx(theta)).ct());
	}
	*/

	ImGreen hb(2*p.norbs, p);
	for_Int(n, 0, p.num_omg) {
		MatCmplx omega = dmat(2*nbx+2*nbz+2*nbx+2*nbz, p.Imz(n));
		hb[n] = cmplx(fvb[0]) * (dmat(INV((omega - cmplx(fvb[1])).diagonal()))) * ((cmplx(fvb[0])).ct());
	}

	return hb;
}

MatReal Bath::matVtomatVfit(const MatReal& matV){
	MatReal matVfit(matV.nrows(),matV.ncols(),0.);
	for_Idx(i, 0, matVfit.ncols()){
		if(i%2==0){
			matVfit[0][i/2] = matV[0][i];
		}
		if(i%2==1){
			matVfit[1][matV.ncols()/2+i/2] = matV[1][i];
		}
	}
	return matVfit;
}

MatReal Bath::matVfittomatV(const MatReal& matVfit){
	MatReal matV(matVfit.nrows(),matVfit.ncols(),0.);
	for_Idx(i, 0, matV.ncols()/2){
		matV[0][i*2]=matVfit[0][i];
		matV[1][i*2+1]=matVfit[1][matV.ncols()/2+i];
	}
	return matV;
}

MatReal Bath::matEtomatEfit(const MatReal& matE){
	MatReal matEfit(matE.nrows(),matE.ncols(),0.);
	for_Idx(i, 0, matE.ncols()){
		if(i%2==0){
			matEfit[i/2][i/2]=matE[i][i];
		}
		if(i%2==1){
			matEfit[matE.ncols()/2+i/2][matE.ncols()/2+i/2]=matE[i][i];
		}
	}
	return matEfit;
}

MatReal Bath::matEfittomatE(const MatReal& matEfit){
	MatReal matE(matEfit.nrows(),matEfit.ncols(),0.);
	for_Idx(i, 0, matEfit.ncols()/2){
		matE[i*2][i*2]=matEfit[i][i];
		matE[i*2+1][i*2+1]=matEfit[matEfit.ncols()/2+i][matEfit.ncols()/2+i];
	}
	return matE;
}

/*
MatReal Bath::udmat(const MatReal& mat_up, const MatReal& mat_down)
{
	MatReal ret(mat_up.nrows() + mat_down.nrows(), mat_up.ncols(), 0.);
	for_Idx(i, 0, mat_up.nrows()) for_Idx(j, 0, mat_up.ncols()) {
		ret[i][j] = mat_up[i][j];
	}
	for_Idx(i, 0, mat_down.nrows()) for_Idx(j, 0, mat_down.ncols()) {
		ret[i + mat_up.nrows()][j] = mat_down[i][j];
	}
	return ret;
}

MatReal Bath::lrmat(const MatReal& mat_left, const MatReal& mat_right)
{
	MatReal ret(mat_left.nrows(), mat_left.ncols() + mat_right.ncols(), 0.);
	for_Idx(i, 0, mat_left.nrows()) for_Idx(j, 0, mat_left.ncols()) {
		ret[i][j] = mat_left[i][j];
	}
	for_Idx(i, 0, mat_right.nrows()) for_Idx(j, 0, mat_right.ncols()) {
		ret[i][j + mat_left.ncols()] = mat_right[i][j];
	}
	return ret;
}
*/

void Bath::hb2vhb(const ImGreen& hb, VEC<ImGreen>& vhb1, VEC<ImGreen>& vhb2, VEC<ImGreen>& vhb3, VEC<ImGreen>& vhb4, VEC<ImGreen>& vhb5, VEC<ImGreen>& vhb6, VEC<ImGreen>& vhb7, VEC<ImGreen>& vhb8)
{
	/*
	for_Int(i, 0, 2) {
		for_Int(j, 0, 2) {
			ImGreen k_tmp(hb, i, j);
			vhb1.push_back(k_tmp);
		}
	}

	for_Int(i, 2, 4) {
		for_Int(j, 2, 4) {
			ImGreen k_tmp(hb, i, j);
			vhb2.push_back(k_tmp);
		}
	}

	for_Int(i, 4, 6) {
		for_Int(j, 4, 6) {
			ImGreen k_tmp(hb, i, j);
			vhb3.push_back(k_tmp);
		}
	}

	for_Int(i, 6, 8) {
		for_Int(j, 6, 8) {
			ImGreen k_tmp(hb, i, j);
			vhb4.push_back(k_tmp);
		}
	}
	*/

	for_Int(i, 0, 1) {
		for_Int(j, 0, 1) {
			ImGreen k_tmp(hb, i, j);
			vhb1.push_back(k_tmp);
		}
	}

	for_Int(i, 1, 2) {
		for_Int(j, 1, 2) {
			ImGreen k_tmp(hb, i, j);
			vhb2.push_back(k_tmp);
		}
	}

	for_Int(i, 2, 3) {
		for_Int(j, 2, 3) {
			ImGreen k_tmp(hb, i, j);
			vhb3.push_back(k_tmp);
		}
	}

	for_Int(i, 3, 4) {
		for_Int(j, 3, 4) {
			ImGreen k_tmp(hb, i, j);
			vhb4.push_back(k_tmp);
		}
	}

	for_Int(i, 4, 5) {
		for_Int(j, 4, 5) {
			ImGreen k_tmp(hb, i, j);
			vhb5.push_back(k_tmp);
		}
	}

	for_Int(i, 5, 6) {
		for_Int(j, 5, 6) {
			ImGreen k_tmp(hb, i, j);
			vhb6.push_back(k_tmp);
		}
	}

	for_Int(i, 6, 7) {
		for_Int(j, 6, 7) {
			ImGreen k_tmp(hb, i, j);
			vhb7.push_back(k_tmp);
		}
	}

	for_Int(i, 7, 8) {
		for_Int(j, 7, 8) {
			ImGreen k_tmp(hb, i, j);
			vhb8.push_back(k_tmp);
		}
	}

}

void Bath::generate_vbs(Vec<MatReal>& vbs1, Vec<MatReal>& vbs2, Vec<MatReal>& vbs3, Vec<MatReal>& vbs4, Vec<MatReal>& vbs5, Vec<MatReal>& vbs6, Vec<MatReal>& vbs7, Vec<MatReal>& vbs8)
{
	/*
	vbs1[0].reset(1, 1, 0.);
	vbs1[1].reset(1, 1, 0.);
	vbs1[2].reset(1, 1, 0.);
	vbs1[3].reset(1, 1, 0.);

    vbs1[0][0][0] = 4*(SQR(p.t[1][0])+SQR(p.t[2][0])+SQR(p.t[3][0]+p.t[3][1]));
	vbs1[1][0][0] = 0.;
	vbs1[2][0][0] = 0.;
	vbs1[3][0][0] = 4*(SQR(p.t[1][1])+SQR(p.t[2][1])+SQR(p.t[3][0]+p.t[3][1]));

	vbs2[0].reset(1, 1, 0.);
	vbs2[1].reset(1, 1, 0.);
	vbs2[2].reset(1, 1, 0.);
	vbs2[3].reset(1, 1, 0.);

    vbs2[0][0][0] = 4*(SQR(p.t[1][0])+SQR(p.t[2][0])+SQR(p.t[3][0]-p.t[3][1]));
	vbs2[1][0][0] = 0.;
	vbs2[2][0][0] = 0.;
	vbs2[3][0][0] = 4*(SQR(p.t[1][1])+SQR(p.t[2][1])+SQR(p.t[3][0]-p.t[3][1]));

	vbs3[0].reset(1, 1, 0.);
	vbs3[1].reset(1, 1, 0.);
	vbs3[2].reset(1, 1, 0.);
	vbs3[3].reset(1, 1, 0.);
	vbs3=vbs1;

	vbs4[0].reset(1, 1, 0.);
	vbs4[1].reset(1, 1, 0.);
	vbs4[2].reset(1, 1, 0.);
	vbs4[3].reset(1, 1, 0.);
	vbs4=vbs2;
	*/
	vbs1[0].reset(1, 1, 0.);
	vbs1[0][0][0] = 4*(SQR(p.t[1][0])+SQR(p.t[2][0]));

	vbs2[0].reset(1, 1, 0.);
	vbs2[0][0][0] = 4*(SQR(p.t[1][0])+SQR(p.t[2][0]));

	vbs3[0].reset(1, 1, 0.);
	vbs3[0][0][0] = 4*(SQR(p.t[1][1])+SQR(p.t[2][1]));

	vbs4[0].reset(1, 1, 0.);
	vbs4[0][0][0] = 4*(SQR(p.t[1][1])+SQR(p.t[2][1]));

	vbs5[0].reset(1, 1, 0.);
	vbs5=vbs1;

	vbs6[0].reset(1, 1, 0.);
	vbs6=vbs2;

	vbs7[0].reset(1, 1, 0.);
	vbs7=vbs3;

	vbs8[0].reset(1, 1, 0.);
	vbs8=vbs4;
}

/*
MatReal Bath::toirrmat(const MatReal& ori, const Int& irr_idx, const Int& nrows, const Int& ncols)
{
	return ori.truncate(irr_idx * nrows, irr_idx * ncols, (irr_idx + 1) * nrows, (irr_idx + 1) * ncols);
}
*/

void Bath::fvb_init()
{
	fvb.reset(2);  //v,e;

	fvb[0].reset(p.norbs*2, 2*nbx+2*nbz+2*nbx+2*nbz, 0.);
	fvb[1].reset(2*nbx+2*nbz+2*nbx+2*nbz, 2*nbx+2*nbz+2*nbx+2*nbz, 0.);
}

MatReal Bath::mat_uur(const Int& nrows, const Int& ncols)
{
	MatReal mat(nrows, ncols, 0.);
	for_Idx(i, 0, nrows) {
		VecReal vec(vec_uur(ncols));
		mat[i] = vec;
	}
	return mat;
}

VecReal Bath::vec_uur(const Int& n)
{
	VecReal vec(n, 0.);
	uur(vec);
	vec -= 0.5;
	vec *= 4;
	return vec;
}

void Bath::fvb_uur()
{
	/*
	fvb[0] = direct_sum(direct_sum(mat_uur(2, 2*nbx), mat_uur(2, 2*nbz)),direct_sum(mat_uur(2, 2*nbx), mat_uur(2, 2*nbz)));
	fvb[1] = dmat(vec_uur(2*nbx+2*nbz+2*nbx+2*nbz));
	*/
	fvb[0] = direct_sum(direct_sum(matVfittomatV(direct_sum(mat_uur(1, nbx), mat_uur(1, nbx))),matVfittomatV(direct_sum(mat_uur(1, nbz), mat_uur(1, nbz)))),direct_sum(matVfittomatV(direct_sum(mat_uur(1, nbx), mat_uur(1, nbx))),matVfittomatV(direct_sum(mat_uur(1, nbz), mat_uur(1, nbz)))));
	fvb[1] = direct_sum(direct_sum(matEfittomatE(dmat(vec_uur(2*nbx))),matEfittomatE(dmat(vec_uur(2*nbz)))),direct_sum(matEfittomatE(dmat(vec_uur(2*nbx))),matEfittomatE(dmat(vec_uur(2*nbz)))));
}

VecReal Bath::fvb2arr(const Vec<MatReal>& fvb, const Int& irr_idx)
{
	/*
	VecReal a_mrq;
	a_mrq.reset(3 * nb / 4, 0.);
	VecReal a_mrqsm;

	for_Idx(i, 0, 1) {
		a_mrqsm.sm(nb / 2, a_mrq.p() + i * nb / 2) = toirrmat(fvb[i], irr_idx, 2, nb / 4).vec();
	}
	for_Idx(i, 1, 2) {
		a_mrqsm.sm(nb / 4, a_mrq.p() + nb / 2 + (i - 1) * nb / 4) = toirrmat(fvb[i], irr_idx, nb / 4, nb / 4).diagonal();
	}
	*/
	VecReal a_mrq;
	if((irr_idx == 0) || (irr_idx == 1) || (irr_idx == 4) || (irr_idx == 5)){
		a_mrq.reset(2*nbx, 0.);
		MatReal matVfit(2,2*nbx);
		MatReal matEfit(2*nbx,2*nbx);
		if((irr_idx == 0) || (irr_idx == 1)){
			matVfit=matVtomatVfit(fvb[0].truncate(0,0,2,2*nbx));
			matEfit=matEtomatEfit(fvb[1].truncate(0,0,2*nbx,2*nbx));
			for_Idx(i, 0, nbx) {
				a_mrq[i]=matVfit[irr_idx][i+nbx*irr_idx];
				a_mrq[i+nbx]=matEfit[i+nbx*irr_idx][i+nbx*irr_idx];
			}
		}
		if((irr_idx == 4) || (irr_idx == 5)){
			matVfit=matVtomatVfit(fvb[0].truncate(4,2*nbx+2*nbz,6,2*nbx+2*nbz+2*nbx));
			matEfit=matEtomatEfit(fvb[1].truncate(2*nbx+2*nbz,2*nbx+2*nbz,2*nbx+2*nbz+2*nbx,2*nbx+2*nbz+2*nbx));
			for_Idx(i, 0, nbx) {
				a_mrq[i]=matVfit[irr_idx-4][i+nbx*(irr_idx-4)];
				a_mrq[i+nbx]=matEfit[i+nbx*(irr_idx-4)][i+nbx*(irr_idx-4)];
			}
		}
	}
	if((irr_idx == 2) || (irr_idx == 3) || (irr_idx == 6) || (irr_idx == 7)){
		a_mrq.reset(2*nbz, 0.);
		MatReal matVfit(2,2*nbz);
		MatReal matEfit(2*nbz,2*nbz);
		if((irr_idx == 2) || (irr_idx == 3)){
			matVfit=matVtomatVfit(fvb[0].truncate(2,2*nbx,4,2*nbx+2*nbz));
			matEfit=matEtomatEfit(fvb[1].truncate(2*nbx,2*nbx,2*nbx+2*nbz,2*nbx+2*nbz));
			for_Idx(i, 0, nbz) {
				a_mrq[i]=matVfit[irr_idx-2][i+nbz*(irr_idx-2)];
				a_mrq[i+nbz]=matEfit[i+nbz*(irr_idx-2)][i+nbz*(irr_idx-2)];
			}
		}
		if((irr_idx == 6) || (irr_idx == 7)){
			matVfit=matVtomatVfit(fvb[0].truncate(6,2*nbx+2*nbz+2*nbx,8,2*nbx+2*nbz+2*nbx+2*nbz));
			matEfit=matEtomatEfit(fvb[1].truncate(2*nbx+2*nbz+2*nbx,2*nbx+2*nbz+2*nbx,2*nbx+2*nbz+2*nbx+2*nbz,2*nbx+2*nbz+2*nbx+2*nbz));
			for_Idx(i, 0, nbz) {
				a_mrq[i]=matVfit[irr_idx-6][i+nbz*(irr_idx-6)];
				a_mrq[i+nbz]=matEfit[i+nbz*(irr_idx-6)][i+nbz*(irr_idx-6)];
			}
		}
	}
	return a_mrq;
}

Vec<MatReal> Bath::allarr2fvb(const VecReal& arr1, const VecReal& arr2, const VecReal& arr3, const VecReal& arr4, const VecReal& arr5, const VecReal& arr6, const VecReal& arr7, const VecReal& arr8)
{
	/*
	Vec<MatReal> allfvb(2);
	for_Idx(i, 0, 2) {
		allfvb[i] = direct_sum(direct_sum(arr2fvb(arr1)[i], arr2fvb(arr2)[i]),direct_sum(arr2fvb(arr3)[i], arr2fvb(arr4)[i]));
	}
	return allfvb;
	*/

	Vec<MatReal> allfvb(2);
	for_Idx(i, 0, 2) {
		allfvb[i] = direct_sum(direct_sum(arr2fvb(arr1, arr2)[i],arr2fvb(arr3, arr4)[i]),direct_sum(arr2fvb(arr5, arr6)[i],arr2fvb(arr7, arr8)[i]));
	}
	return allfvb;
}

Vec<MatReal> Bath::arr2fvb(const VecReal& arr1,const VecReal& arr2)
{
	/*
	Vec<MatReal> fvb(2);
	for_Idx(i, 0, 1) {
		fvb[i] = arr.truncate(i * nb / 2, (i + 1) * nb / 2).mat(2, nb / 4);
	}
	for_Idx(i, 1, 2) {
		fvb[i] = dmat(arr.truncate((i - 1) * nb / 4 + nb / 2, (i - 0) * nb / 4 + nb / 2));
	}
	return fvb;
	*/
	Vec<MatReal> fvb(2);
	Int arr1size=arr1.size();
	Int arr2size=arr2.size();
	fvb[0] = matVfittomatV(direct_sum(arr1.truncate(0,arr1size/2).mat(1,arr1size/2),arr2.truncate(0,arr2size/2).mat(1,arr2size/2)));
	fvb[1] = matEfittomatE(direct_sum(dmat(arr1.truncate(arr1size/2,arr1size)),dmat(arr2.truncate(arr2size/2,arr2size))));
	return fvb;
}

void Bath::bth_write_fvb(Int iter_cnt) const {
	using namespace std;

	OFS ofs(bix + prefill0(iter_cnt, 3) + ".fvb.txt");
	ofs << iofmt("sci");
	//Int n=nb/4;
	for_Int(i, 0, 1) {
		switch (i){
			case 0:
				ofs <<setw(w_Real)<<"v"<<endl;
				break;
			default:
				break;
		}
		for_Int(j,0,2*p.norbs){
			for_Int(k,0,2*nbx+2*nbz+2*nbx+2*nbz){
				ofs<<setw(w_Real)<<fvb[i][j][k];
			}
			ofs<<endl;
		}
	}
	for_Int(i,1,2){
		switch (i){
			case 1:
				ofs <<setw(w_Real)<<"e"<<endl;
				break;
			default:
				break;
		}
		for_Int(j,0,2*nbx+2*nbz+2*nbx+2*nbz){
			for_Int(k,0,2*nbx+2*nbz+2*nbx+2*nbz){
				ofs<<setw(w_Real)<<fvb[i][j][k];
			}
			ofs<<endl;
		}
	}
	ofs.close();
}

Vec<MatReal> Bath::bth_read_fvb(const Str& file) const{
	Vec<MatReal> fvb_tmp(2);
	/*
	Int n=nb/4;
	fvb_tmp[0].reset(8,4*n);
	fvb_tmp[1].reset(4*n,4*n);
	*/
	fvb_tmp[0].reset(2*p.norbs,2*nbx+2*nbz+2*nbx+2*nbz);
	fvb_tmp[1].reset(2*nbx+2*nbz+2*nbx+2*nbz,2*nbx+2*nbz+2*nbx+2*nbz);
	IFS ifs(file);
	if (!ifs) {
		WRN(STR("file opening failed with ") + NAV(file));
	}
	else {
		for_Idx(i,0,1){
			Str t;
			ifs >>t;
			for_Int(j,0,2*p.norbs){
				for_Int(k,0,2*nbx+2*nbz+2*nbx+2*nbz){
					ifs>>fvb_tmp[i][j][k];
				}
			}
		}
		for_Idx(i,1,2){
			Str t;
			ifs >>t;
			for_Int(j,0,2*nbx+2*nbz+2*nbx+2*nbz){
				for_Int(k,0,2*nbx+2*nbz+2*nbx+2*nbz){
					ifs>>fvb_tmp[i][j][k];
				}
			}
		}
	}
	ifs.close();
	return fvb_tmp;
}

void Bath::bth_get_fvb(ImGreen& hb,Int iter_cnt,Str& str,Int fitorread){
	
	if(fitorread==1){
		number_bath_fit(hb, iter_cnt);
		if (mm) { 
			bth_write_fvb(iter_cnt);
			/*
			Vec<MatReal> fvb_t=bth_read_fvb(str);
			for_Idx(i,0,6){
				WRN(NAV2(i,fvb_t[i]));
			}
			*/
		}
	}else if(fitorread==2){
		Vec<MatReal> fvb_t=bth_read_fvb(str);
		fvb=fvb_t;
		/*
		if (mm) { 
			for_Idx(i,0,6){
				WRN(NAV2(i,fvb[i]));
			}
		}
		*/
	}
	
}

