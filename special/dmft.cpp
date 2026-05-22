/*
coded by Jia-Ming Wang (jmw@ruc.edu.cn, RUC, China) date 2022
*/

#include "dmft.h"

DMFT::DMFT(const MyMpi& mm_i, Prmtr& prmtr_i, const Model& mdl_i):
	mm(mm_i), p(prmtr_i), mdl(mdl_i), iter_cnt(0), gfloc(p.norbs * 2, p),
	se_err({ 1.e99,1.e98,1.e97 ,1.e96 ,1.e95}), seloc(p.norbs * 2, p),
	//se_err({ 1.e99 }),
	p_n(0.),
	m_m(0.),
	d_p(0.),
	p_p(0.),
    cffnAxupnAxdn(0.),
    cffnAzupnAzdn(0.),
    cffnAxnAz(0.),
    SzAxSzBx(0.),
    SzAzSzBz(0.),
    SzAxSzAz(0.),
    SzBxSzBz(0.),
    SzAxSzBz(0.),
    local_Sz2(0.)
{
	// make random seed output together
	{ mm.barrier(); SLEEP(1); }
	Bath bth(mm, p);
	IFS ifs("bi/000.fvb.txt");	if (ifs) bth.fvb = bth.bth_read_fvb("bi/000.fvb.txt");
	Impurity imp(mm, p, bth, mdl);
	// NORG norg_stage1(mm, p); shift_norg_restrain(); 
	//NORG norg_stage2(mm, p);

    //NORG norg_stage1(mm, p);
	IFS ifss("bi/input_seloc.txt");	if (ifss) seloc = ImGreen(p.norbs * 2, p, "bi/input_seloc.txt");	
	seloc_input.push_back(seloc);                                               if (mm) seloc.write("seloc", iter_cnt);
    mdl.find_gfloc(seloc,gfloc);                                                if (mm) gfloc.write("gfloc", iter_cnt);
	{ mm.barrier(); SLEEP(1); }
    update_phy();   log("initialize");                                          //if (mm) gfloc.write("gfloc1", iter_cnt); if (mm) seloc.write("seloc1", iter_cnt);
    VEC<MatReal> norg_tempU;
    
    Int index = -1;
    VecInt iter_index(p.iter_max,-1);
	while (iter_cnt < p.iter_max && !converged())  
	{
		++iter_cnt;
		ImGreen g0effinv = gfloc.inverse() + seloc;						        if (mm) gfloc.write("gfloc", iter_cnt); if (mm) seloc.write("seloc", iter_cnt);
		ImGreen g0eff = g0effinv.inverse();		 		                        if (mm) g0eff.write("g0eff", iter_cnt);  
		ImGreen hb = find_hb(g0effinv);											//if (mm) hb.write("hb_old", iter_cnt);
        rotate_impurity_model_g(hb);                                            if (mm) hb.write("hb_c2v", iter_cnt);
		if(!ifs || iter_cnt != 1) bth.number_bath_fit(hb, iter_cnt);
        //bth.number_bath_fit(hb, iter_cnt);
        imp.update();
        /*
		NORG norg(mm, p);
		norg.up_date_h0_to_solve(imp.impH, 1);	
        */
        //auto_nooc("ful_pcl_sch", imp);	NORG norg(mm, p);

        p.npartical={6,4,6,4};
        p.control_divs[1] = VecInt{2,  0,  4,  2,  4,  0};
        p.control_divs[2] = VecInt{2,  0,  2,  2,  2,  0};
        p.control_divs[3] = VecInt{2,  0,  4,  2,  4,  0};
        p.control_divs[4] = VecInt{2,  0,  2,  2,  2,  0};
        NORG norg(mm, p);

		if (iter_cnt > 1){
            norg.uormat = norg_tempU;	
        }
        norg.up_date_h0_to_solve(imp.impH, 1);	
        //if(mm) WRN(NAV(imp.impH.first));
        if(mm) std::cout << "The groundE_no-inter" << iofmt("sci") << norg.return_nointeractions_ground_state_energy(imp.impH.first) << std::endl;
        if(mm) WRN(NAV2("g0imp",imp.h0));
        
        VecReal prmtrlog_tmp = norg.write_impurtiy_occupation(iter_cnt);
        cffnAxupnAxdn = prmtrlog_tmp[0];
        cffnAzupnAzdn = prmtrlog_tmp[1];
        cffnAxnAz = prmtrlog_tmp[2];
        SzAxSzBx = prmtrlog_tmp[3];
        SzAzSzBz = prmtrlog_tmp[4];
        SzAxSzAz = prmtrlog_tmp[5];
        SzBxSzBz = prmtrlog_tmp[6];
        SzAxSzBz = prmtrlog_tmp[7];
        local_Sz2 = prmtrlog_tmp[8];

        norg.write_gscfnsz_probability(iter_cnt);
        
        ImGreen g0imp(p.norbs * 2, p);	imp.find_g0(g0imp);						if (mm) g0imp.write("g0imp", iter_cnt);
        //ImGreen gfimp(p.norbs * 2, p);	norg_stage1.get_gimp_eigpairs(gfimp);	    if (mm) gfimp.write("gfimp", iter_cnt);
        ImGreen gfimp(p.norbs * 2, p);  norg.get_g_by_KCV_spup(gfimp);		if (mm) gfimp.write("gfimp", iter_cnt);
        if(mm) std::cout << "The average of Green function" << iofmt("sci") << gfimp.particle_number() << std::endl;
        // norg_stage2.modify_by_krylov_correct_vec();
        
        ImGreen g0imp_inv = g0imp.inverse();                                    if (mm) g0imp_inv.write("g0imp_inv", iter_cnt);                                 
        ImGreen gfimp_inv = gfimp.inverse();                                    if (mm) gfimp_inv.write("gfimp_inv", iter_cnt);
        ImGreen gfimp_c2v = gfimp;       rotate_impurity_model_g(gfimp_c2v);                     if (mm) gfimp_c2v.write("gfimp_c2v", iter_cnt);
        ImGreen seimp(p.norbs * 2, p);  
        seimp = g0imp_inv - gfimp_inv;		                                    if (mm) seimp.write("seimp", iter_cnt);
        ImGreen seimp_c2v = seimp;       rotate_impurity_model_g(seimp_c2v);                     if (mm) seimp_c2v.write("seimp_c2v", iter_cnt);
		append_se_err(seloc.error(seimp));
        // seloc = seimp;                                                          if (mm) seloc.write("seloc", iter_cnt);
        // pulay_mixing(seimp);                                                    if (mm) seloc.write("seloc", iter_cnt);
        //seloc = Cmplx(0.5) * seloc + Cmplx(0.5) * seimp;						if (mm) seloc.write("seloc", iter_cnt);
        seloc = Cmplx(0.5) * seloc + Cmplx(0.5) * seimp;						    if (mm) seloc.write("seloc", iter_cnt);
        mdl.find_gfloc(seloc,gfloc);											if (mm) gfloc.write("gfloc", iter_cnt);
        ImGreen seloc_c2v =seloc;        rotate_impurity_model_g(seloc_c2v);                     if (mm) seloc_c2v.write("seloc_c2v", iter_cnt);
        ImGreen gfloc_c2v =gfloc;        rotate_impurity_model_g(gfloc_c2v);                     if (mm) gfloc_c2v.write("gfloc_c2v", iter_cnt);
        update_phy();                                                           log("se_err_update");
        if(converged()){
            if(mm){
                log("se_err_converge");
                OFS ofs(p.ofx + ".opt.txt", std::ios::app);
			    print_log("opt", ofs);
			    ofs.close();
                seloc.write("mu" + STR(p.mu) + "seloc");
                gfloc.write("mu" + STR(p.mu) + "gfloc");
            }
            ImGreen seloc_c2v(seloc); rotate_impurity_model_g(seloc_c2v);    if (mm) seloc_c2v.write("mu" + STR(p.mu) + "seloc_c2v");
            ImGreen gfloc_c2v(gfloc); rotate_impurity_model_g(gfloc_c2v);    if (mm) gfloc_c2v.write("mu" + STR(p.mu) + "gfloc_c2v");
            if(mm) {
                OFS ofs(p.ofx + "average_gf", std::ios::app);
                ofs << "mu = " << p.mu << gfloc.particle_number() << std::endl;
			    ofs.close();
                OFS ofss(p.ofx + "average_gf_bonding", std::ios::app);
                ofss << "mu = " << p.mu << gfloc_c2v.particle_number() << std::endl;
			    ofss.close();
            }
            if(mm) std::cout << "The average of bonding-gf" << iofmt("sci") << gfloc.particle_number() << std::endl;
            ReGreen g0imp_re(p.norbs * 2, p);	imp.find_g0(g0imp_re);					        if (mm) g0imp_re.write("mu" + STR(p.mu) + "g0imp_re");
            ReGreen gimp_re(p.norbs * 2, p);	norg.get_g_by_KCV_spup(gimp_re);			    if (mm) gimp_re.write("mu" + STR(p.mu) + "gimp_re");
	        ReGreen se_re = g0imp_re.inverse() - gimp_re.inverse();					            if (mm) se_re.write("mu" + STR(p.mu) + "se_re");
	        ReGreen gfloc_re(p.norbs * 2, p);	mdl.find_gfloc(se_re, gfloc_re);		        if (mm) gfloc_re.write("mu" + STR(p.mu) + "gfloc_re");
            akomg(se_re);
            rotate_impurity_model_g(se_re);						                                    if (mm) se_re.write("mu" + STR(p.mu) + "se_re_c2v");
            rotate_impurity_model_g(gfloc_re);						                                if (mm) gfloc_re.write("mu" + STR(p.mu) + "gfloc_re_c2v");
            // p.mu += 0.2;
            // p.t[0] -= 0.2;
            // res_past.clear();
            // seloc_input.clear();
            // seloc_input.push_back(seloc);
       }  
       norg_tempU = norg.uormat;
	}
}

// -------------------------------------------------- bethe lattice --------------------------------------------------

void DMFT::auto_nooc(Str mode, const Impurity& imp) {
	if(mode == "ful_pcl_sch"){
		Occler opcler(mm, p);
		VEC<MatReal> uormat;
		VecInt ordeg(p.norbs, 0), nppso;
		//for_Int(i, 0, p.nband) for_Int(j, 0, 2) ordeg[i * 2 + j] = i + 1;
        ordeg=VecInt{1,2,1,2};
		Vec<VecInt> controler(MAX(ordeg) + 1, VecInt(p.ndiv, 0));
		//MatReal occnum, occweight;

        Vec<VecReal> occnum(p.norg_sets), occweight(p.norg_sets);
		occnum[0].reset(p.nxbath,0.);
		occnum[1].reset(p.nzbath,0.);
		occnum[2].reset(p.nxbath,0.);
		occnum[3].reset(p.nzbath,0.);

		controler[0] = p.control_divs[0];
		{
            //if(mm) WRN(NAV(p.control_divs));
			NORG norg(opcler.find_ground_state_partical(imp.impH, VecInt{1,2,1,2}));
            //if(mm) WRN(NAV(norg.p.control_divs));
			uormat = norg.uormat;
			//occnum = norg.occnum.mat(p.norg_sets, p.n_rot_orb / p.norg_sets);occweight = occnum;
            VecReal occnum_lst=norg.occnum;
            for_Int(i, 0, occnum_lst.size()){
                if(i<p.nxbath){
                    occnum[0][i]=occnum_lst[i];
                }else if(i<(p.nxbath+p.nzbath)){
                    occnum[1][i-p.nxbath]=occnum_lst[i];
                }else if(i<(p.nxbath+p.nzbath+p.nxbath)){
                    occnum[2][i-p.nxbath-p.nzbath]=occnum_lst[i];
                }else if(i<(p.nxbath+p.nzbath+p.nxbath+p.nzbath)){
                    occnum[3][i-p.nxbath-p.nzbath-p.nxbath]=occnum_lst[i];
                }
            }
            occweight = occnum;

			nppso = norg.scsp.nppso;
			p.npartical = norg.scsp.nppso;

            for_Int(i, 0, p.norg_sets){
            p.control_divs[i+1][2]=norg.p.control_divs[i+1][1];
            p.control_divs[i+1][1]=0;
            p.control_divs[i+1][4]=norg.p.control_divs[i+1][5];
            p.control_divs[i+1][5]=0;
        }
		}
		//for_Int(i, 0, p.norg_sets) for_Int(j, 0, p.n_rot_orb/p.norg_sets) occweight[i][j] = occnum[i][j] > 0.5 ? (1 - occnum[i][j]) : occnum[i][j];
        for_Int(i, 0, p.norg_sets){
			for_Int(j, 0, occnum[i].size()){
				occweight[i][j] = occnum[i][j] > 0.5 ? (1 - occnum[i][j]) : occnum[i][j];
			}
		}
        /*
		for_Int(i, 0, MAX(ordeg)){
			Int o(0), freze_o(0), e(0), freze_e(0), orb_rep(0), nooc_o(0), nooc_e(0);
			for_Int(j, 0, p.norg_sets) {orb_rep = j; if(ordeg[j] == i + 1) break;}
			o = nppso[orb_rep] - (p.control_divs[orb_rep + 1][0]+p.control_divs[orb_rep + 1][p.ndiv / 2])/2; e = p.nI2B[orb_rep] - nppso[orb_rep];
			for_Int(j, 0, o) 							if(occweight[orb_rep][j] < 1e-8) freze_o++;
			for_Int(j, nppso[orb_rep], p.nI2B[orb_rep])	if(occweight[orb_rep][j] < 1e-8) freze_e++;
			nooc_o = o - freze_o; nooc_e = e - freze_e;
            if(nooc_o<0){
                nooc_e=nooc_e+nooc_o;
                nooc_o=0;
            }
            if(nooc_e<0){
                nooc_o=nooc_e+nooc_o;
                nooc_e=0;
            }
            if(freze_o<0){
                freze_e=freze_e+freze_o;
                freze_o=0;
            }
            if(freze_e<0){
                freze_o=freze_e+freze_o;
                freze_e=0;
            }
			controler[i+1] = p.if_norg_imp ?  VecInt{freze_o, nooc_o, p.control_divs[orb_rep + 1][0], p.control_divs[orb_rep + 1][p.ndiv / 2], nooc_e, freze_e } : VecInt{p.control_divs[orb_rep + 1][0], freze_o, nooc_o, p.control_divs[orb_rep + 1][p.ndiv / 2], nooc_e, freze_e };
		}
        */
        /*
        for_Int(i, 0, MAX(ordeg)){
            controler[i+1][0]=p.control_divs[i+1][0];
            controler[i+1][1]=0;
            controler[i+1][2]=p.control_divs[i+1][1];
            controler[i+1][3]=p.control_divs[i+1][3];
            controler[i+1][4]=p.control_divs[i+1][5];
            controler[i+1][5]=0;
        }
        */
		// if(mm) WRN(NAV(controler));
		// p.if_norg_imp = true; p.after_modify_prmtr(); 
		//p.according_controler(controler, ordeg);
        if(mm) WRN(NAV(p.control_divs));
	}
}

ImGreen DMFT::find_hb(const ImGreen& g0eff_inv) const
{
	ImGreen hb(g0eff_inv);
	MatCmplx h0loc_d = cmplx(mdl.hmlt0loc());
	for_Int(n, 0, p.num_omg) {
        hb[n] *= -1;
        hb[n] += dmat(hb.norbs, hb.z(n)) - h0loc_d;
    }
	//WRN(NAV(h0loc_d));
	return hb;
}

void DMFT::rotate_lattice_model_g(Green &g) const{
    MatCmplx u = cmplx(direct_sum(p.c2u, p.c2u));
    for_Int(n, 0, g.nomgs) {
        g[n] = u.ct() * g[n] * u;
    }
}

void DMFT::anti_rotate_lattice_model_g(Green &g) const{
    MatCmplx u = cmplx(direct_sum(p.c2u, p.c2u));
    for_Int(n, 0, g.nomgs) {
        g[n] = u * g[n] * u.ct();
    }
}

void DMFT::rotate_impurity_model_g(Green &g) const{
    MatCmplx u = cmplx(direct_sum(direct_sum(p.impurity_c2u, p.impurity_c2u),direct_sum(p.impurity_c2u, p.impurity_c2u)));
    for_Int(n, 0, g.nomgs) {
        g[n] = u.ct() * g[n] * u;
    }
}

void DMFT::anti_rotate_impurity_model_g(Green &g) const{
    MatCmplx u = cmplx(direct_sum(direct_sum(p.impurity_c2u, p.impurity_c2u),direct_sum(p.impurity_c2u, p.impurity_c2u)));
    for_Int(n, 0, g.nomgs) {
        g[n] = u * g[n] * u.ct();
    }
}

void DMFT::update_phy() {
	using namespace std;
    MatReal nloc_up = dmat(p.norbs,1.); 
    MatReal mloc_up = dmat(p.norbs, 1.);
    MatReal nloc = direct_sum(nloc_up, nloc_up);
    MatReal average = gfloc.particle_number();
    if(mm)  std::cout << "number of partical matrix is : " << average << endl;  
    ImGreen gfloc_c2v =gfloc;        rotate_impurity_model_g(gfloc_c2v);
    MatReal c2v_average = gfloc_c2v.particle_number();  
    if(mm)  std::cout << "number of c2v partical matrix is : " << c2v_average << endl;  
    p_n = 0.;
    for_Int(i, 0, p.norbs * 2) {
     	p_n += nloc[i][i] * average[i][i];
    }
    intra_x=average[4][0];
    inter_x=average[5][0];
    intra_z=average[6][1];
    inter_z=average[7][1];

    c2v_bond_nx = average[0][0];
    c2v_antibond_nx = average[1][1];
    c2v_bond_nz = average[2][2];
    c2v_antibond_nz = average[3][3];

    /*
    c2_bond_nx = (average[0][0]+average[0][1]+average[1][0]+average[1][1]+average[4][4]+average[4][5]+average[5][4]+average[5][5])*0.5;
    c2_antibond_nx = (average[0][0]-average[0][1]-average[1][0]+average[1][1]+average[4][4]-average[4][5]-average[5][4]+average[5][5])*0.5;
    c2_bond_nz = (average[2][2]+average[2][3]+average[3][2]+average[3][3]+average[6][6]+average[6][7]+average[7][6]+average[7][7])*0.5;
    c2_antibond_nz = (average[2][2]-average[2][3]-average[3][2]+average[3][3]+average[6][6]-average[6][7]-average[7][6]+average[7][7])*0.5;
    */

}

MatCmplx DMFT::find_dk(Real kx, Real ky) {    
    MatCmplx d_k(p.norbs, p.norbs, 0.);
    d_k[0][1] = -(1. + exp(-I * kx));
    d_k[1][0] = -(1. + exp(I * kx));
    d_k[0][2] = (1. + exp(-I * ky));
    d_k[2][0] = (1. + exp(I * ky));
    d_k[1][3] = (1. + exp(-I * ky));
    d_k[3][1] = (1. + exp(I * ky));
    d_k[2][3] = -(1. + exp(-I * kx));
    d_k[3][2] = -(1. + exp(I * kx));

    MatCmplx dk(2 * p.norbs, 2 * p.norbs, 0.);
    for_Int(i, 0, p.norbs) {
        for_Int(j, 0, p.norbs) {
            dk[i][j + p.norbs] = d_k[i][j];
            dk[j + p.norbs][i] = d_k.ct()[j][i];
        }
    }
    return dk;
}

MatCmplx DMFT::find_pk(Real kx, Real ky) {    
    MatCmplx pi_k(p.norbs, p.norbs, 0.);
    pi_k[0][1] = -(1. + exp(-I * kx));
    pi_k[1][0] = (1. + exp(I * kx));
    pi_k[0][2] = (1. + exp(-I * ky));
    pi_k[2][0] = -(1. + exp(I * ky));
    pi_k[1][3] = -(1. + exp(-I * ky));
    pi_k[3][1] = (1. + exp(I * ky));
    pi_k[2][3] = (1. + exp(-I * kx));
    pi_k[3][2] = -(1. + exp(I * kx));

    MatCmplx pk(2 * p.norbs, 2 * p.norbs, 0.);
    for_Int(i, 0, p.norbs) {
        for_Int(j, 0, p.norbs) {
            pk[i][j + p.norbs] = pi_k[i][j];
            pk[j + p.norbs][i] = pi_k.ct()[j][i];
        }
    }
    return pk;
}

void DMFT::pulay_mixing(const ImGreen &seimp) {
    Int len_std = 5;
    ImGreen res = seimp - seloc;
    res_past.push_back(res);
    if (res_past.size() > len_std) {
        seloc_input.erase(seloc_input.begin());
        res_past.erase(res_past.begin());
    }

    Int len = res_past.size();
    VecReal beta(len);
    for_Int(i, 0, len) {
        // beta[len - 1 - i] = exp(-(iter_cnt - i - 1));
        beta[len - 1 - i] = 1.;
    }

    MatReal temp(len + 1, len + 1, 0.);
    MatReal alpha(len + 1, 1, 0.);
    for_Int(i, 0, len) {
        for_Int(j, i, len) {
            temp[i][j] = dot(res_past[i], res_past[j]);
            temp[j][i] = temp[i][j];
        }
    }
    for_Int(i, 0, len) {
        temp[len][i] = 1.;
        temp[i][len] = 1.;
    }
    alpha[len] = 1.;
    Int info = gaussj(temp, alpha);    
    seloc -= seloc;
    for_Int(i, 0, len) {
        seloc += alpha[i][0] * (seloc_input[i] + beta[i] * res_past[i]);
        res_past[i].write("res_past"+STR(i), iter_cnt);
    }
    seloc_input.push_back(seloc);
}


void DMFT::akomg(const ReGreen &se_re){
    using namespace std;
    if (mm) {
        OFS ofs("io/fermi_face.txt");
        Real lenx = 100;
        Real leny = 100;
        VecPartition vp(mm.np(), mm.id(), lenx + 1);
        for_Int(i, 0, lenx + 1) {
            for_Int(j, 0, leny + 1) {
                Real kx = -pi_Real + (2 * pi_Real / lenx) * i;
                Real ky = -pi_Real + (2 * pi_Real / lenx) * j;
                ofs << "  " << setw(w_Real) << kx;
                ofs << "  " << setw(w_Real) << ky;
                MatCmplx g0k = mdl.find_G_k_omg(kx, ky, p.Im_z[0], seloc[0]);
                for_Int(row, 0, p.norbs) {
                    ofs << "  " << setw(w_Real) << imag(g0k[row][row]);
                }
                ofs << endl;
            }
        }
        ofs.close();
    }
    if(mm){
        OFS ofs("io/energy-band.txt");
        Real lenband = 314;
        for_Int(n, 0, p.Re_z.size()) {
            Int j = 0;
            for_Int(i, 0, lenband) {
                Real kx = (pi_Real / lenband) * i;
                Real ky = 0.;
                MatCmplx gk = mdl.find_G_k_omg(kx, ky, p.Re_z[n], seloc[n]);
                ofs << "  " << setw(w_Real) << j;
                ofs << "  " << setw(w_Real) << p.Reomg(n);
                ofs << "  " << setw(w_Real) << kx;
                ofs << "  " << setw(w_Real) << ky;
                for_Int(row, 0, p.norbs) {
                    ofs << "  " << setw(w_Real) << -imag(gk[row][row])/ pi_Real;
                }
                ofs << endl;
                j++;
            }
            for_Int(i, 0, lenband) {
                Real kx = pi_Real;
                Real ky = (pi_Real / lenband) * i;
                MatCmplx gk = mdl.find_G_k_omg(kx, ky, p.Re_z[n], seloc[n]);
                ofs << "  " << setw(w_Real) << j;
                ofs << "  " << setw(w_Real) << p.Reomg(n);
                ofs << "  " << setw(w_Real) << kx;
                ofs << "  " << setw(w_Real) << ky;
                for_Int(row, 0, p.norbs) {
                    ofs << "  " << setw(w_Real) << -imag(gk[row][row])/ pi_Real;
                }
                ofs << endl;
                j++;
            }
            for_Int(i, 0, lenband) {
                Real kx = pi_Real - (pi_Real / lenband) * i;
                Real ky = pi_Real - (pi_Real / lenband) * i;
                MatCmplx gk = mdl.find_G_k_omg(kx, ky, p.Re_z[n], seloc[n]);
                ofs << "  " << setw(w_Real) << j;
                ofs << "  " << setw(w_Real) << p.Reomg(n);
                ofs << "  " << setw(w_Real) << kx;
                ofs << "  " << setw(w_Real) << ky;
                for_Int(row, 0, p.norbs) {
                    ofs << "  " << setw(w_Real) << -imag(gk[row][row]) / pi_Real;
                }
                ofs << endl;
                j++;
            }
        }
        ofs.close();
    }
}