#include "impurity.h"

//p.nbath: number of baths * 2 (the factor of 2 accounts for spin-up and spin-down per bath), number of pairs = nbath/2 = p.nbath/4, each pair contains 2 baths
Impurity::Impurity(const MyMpi &mm_i, const Prmtr &prmtr_i, const Bath &bth_i, const Model &mdl_i, const Str &file)
    : mm(mm_i), p(prmtr_i), bth(bth_i), mdl(mdl_i), nb(p.nbath), nbx(p.nxbath/2), nbz(p.nzbath/2), ni(2 * p.norbs), ns(2 * p.norbs + p.nbath),
      V(2 * p.norbs, p.nbath, 0.), E(p.nbath, p.nbath, 0.), h0(2 * p.norbs + p.nbath, 2 * p.norbs + p.nbath, 0.) {
    //find_ve();
    // find_ve_for_test();
    //set_factor();
    // if(mm) WRN(NAV(h0));
}

using namespace std;

// rely on imp model's frame
void Impurity::find_g0(Green &g0) const {

    MatCmplx Z(ns, ns);
    // for_Int(kind, 0, p.a.size()) {
    for_Int(n, 0, g0.nomgs) {
        Z = g0.z(n);
        MatCmplx g0_z = matinvlu(Z - cmplx(h0));
        for_Int(i, 0, ni/4) {
            for_Int(j, 0, ni/4) {
                g0[n][i][j] = g0_z[i][j];
            }
        }
        for_Int(i, ni/4, ni/2) {
            for_Int(j, ni/4, ni/2) {
                g0[n][i][j] = g0_z[i+2*nbx][j+2*nbx];
            }
        }
        for_Int(i, ni/2, 3*(ni/4)) {
            for_Int(j, ni/2, 3*(ni/4)) {
                g0[n][i][j] = g0_z[i+2*nbx+2*nbz][j+2*nbx+2*nbz];
            }
        }
        for_Int(i, 3*(ni/4), ni) {
            for_Int(j, 3*(ni/4), ni) {
                g0[n][i][j] = g0_z[i+2*nbx+2*nbz+2*nbx][j+2*nbx+2*nbz+2*nbx];
            }
        }
    }
}

//rely on imp model's frame
void Impurity::find_hb(Green &hb) const {
    for_Int(n, 0, hb.nomgs) {
        const MatCmplx Z=dmat(ni,hb.z(n));
        MatCmplx S = matinvlu(Z - cmplx(E));
        hb[n] = cmplx(V) * S * cmplx(V).co();
    }
}

/*
void Impurity::find_ve_for_test()
{
    MatReal c2vu(4, 4, 0.5);
    c2vu[2][1] *= -1;
    c2vu[3][1] *= -1;
    c2vu[1][2] *= -1;
    c2vu[3][2] *= -1;
   	c2vu[1][3] *= -1;
    c2vu[2][3] *= -1;
    //nb=8*theta.size();
    VecReal theta({-0.312546, 0.159346});
    VecReal delta({-0.474855, 0.0667285});
    VecReal epson({-0.474855, 0.0667285});
    Int halfnb_qrt = theta.size();
    VecReal ksi = SQRT(epson * epson + delta * delta);
    VecReal u = delta * INV(SQRT(2. * ksi * (ksi - epson)));
    VecReal v = SQRT(VecReal(halfnb_qrt, 1.) - u * u);
    const MatReal unitm = dmat(4, 1.);
    VEC<Real> E_up;
    for_Int(n, 0, halfnb_qrt) {
        MatReal Theta_n = theta[n] * unitm * c2vu;
        VecReal un_vec({1., u[n], u[n], 1.});
        VecReal vn_vec({0., -v[n], v[n], 0.});
        VecReal en_vec({epson[n], ksi[n], ksi[n], epson[n]});
        MatReal Theta = Theta_n * dmat(un_vec);
        MatReal Delta = Theta_n * dmat(vn_vec);
        for_Int(i, 0, 4) {
            E_up.push_back(en_vec[i]);
            for_Int(j, 0, 4) {
                Int col = j + 4 * n;
                V[i][col] = Theta[i][j];
                V[i + ni / 2][col + nb / 2] = -Theta[i][j];
                V[i][col + nb / 2] = -Delta[i][j];
                V[i + ni / 2][col] = -Delta[i][j];
            }
        }
    }
    E=direct_sum(dmat(VecReal(E_up)),-dmat(VecReal(E_up)));
}
*/

//---------------------------------------------Private function---------------------------------------------

//rely on the format of bath and model
void Impurity::set_factor() {
    // set hyb part and bath part
    // set imp part
    /*
    const MatReal h0loc = mdl.hmlt0loc();
    for_Int(i, 0, ni) {
        for_Int(j, 0, ni) {
            h0[i][j] = h0loc[i][j];
        }
    }

    for_Int(j, 0, nb) {
        const Int b = j + ni;
        for_Int(i, 0, ni) {
            h0[i][b] = V[i][j];
            h0[b][i] = V.ct()[j][i];
        }
        h0[b][b] = E[j][j];
    }
    */
    /*
    const MatReal h0loc = mdl.hmlt0loc();
    for_Int(i, 0, ni/2) {
        for_Int(j, 0, ni/2) {
            h0[i][j] = h0loc[i][j];
        }
    }
    for_Int(j, 0, nb/2) {
        const Int b = j + ni/2;
        for_Int(i, 0, ni/2) {
            h0[i][b] = V[i][j];
            h0[b][i] = V.ct()[j][i];
        }
        h0[b][b] = E[j][j];
    }
    for_Int(i, ni/2, ni) {
        Int b = i + nb/2;
        for_Int(j, ni/2, ni) {
            Int c = j + nb/2;
            h0[b][c] = h0loc[i][j];
        }
    }
    for_Int(j, nb/2, nb) {
        const Int b = j + ni;
        for_Int(i, ni/2, ni) {
            Int c = i + nb/2;
            h0[c][b] = V[i][j];
            h0[b][c] = V.ct()[j][i];
        }
        h0[b][b] = E[j][j];
    }
    */
    const MatReal h0loc = mdl.hmlt0loc();
    for_Int(i, 0, ni/4) {
        for_Int(j, 0, ni/4) {
            h0[i][j] = h0loc[i][j];
        }
    }
    for_Int(j, 0, 2*nbx) {
        const Int b = j + ni/4;
        for_Int(i, 0, ni/4) {
            h0[i][b] = V[i][j];
            h0[b][i] = V.ct()[j][i];
        }
        h0[b][b] = E[j][j];
    }

    for_Int(i, ni/4, ni/2) {
        Int b = i + 2*nbx;
        for_Int(j, ni/4, ni/2) {
            Int c = j + 2*nbx;
            h0[b][c] = h0loc[i][j];
        }
    }
    for_Int(j, 2*nbx, 2*nbx+2*nbz) {
        const Int b = j + ni/2;
        for_Int(i, ni/4, ni/2) {
            Int c = i + 2*nbx;
            h0[c][b] = V[i][j];
            h0[b][c] = V.ct()[j][i];
        }
        h0[b][b] = E[j][j];
    }

    for_Int(i, ni/2, 3*(ni/4)) {
        Int b = i + 2*nbx+2*nbz;
        for_Int(j, ni/2, 3*(ni/4)) {
            Int c = j + 2*nbx+2*nbz;
            h0[b][c] = h0loc[i][j];
        }
    }
    for_Int(j, 2*nbx+2*nbz, 2*nbx+2*nbz+2*nbx) {
        const Int b = j + 3*(ni/4);
        for_Int(i, ni/2, 3*(ni/4)) {
            Int c = i + 2*nbx+2*nbz;
            h0[c][b] = V[i][j];
            h0[b][c] = V.ct()[j][i];
        }
        h0[b][b] = E[j][j];
    }

    for_Int(i, 3*(ni/4), ni) {
        Int b = i + 2*nbx+2*nbz+2*nbx;
        for_Int(j, 3*(ni/4), ni) {
            Int c = j + 2*nbx+2*nbz+2*nbx;
            h0[b][c] = h0loc[i][j];
        }
    }
    for_Int(j, 2*nbx+2*nbz+2*nbx, 2*nbx+2*nbz+2*nbx+2*nbz) {
        const Int b = j + ni;
        for_Int(i, 3*(ni/4), ni) {
            Int c = i + 2*nbx+2*nbz+2*nbx;
            h0[c][b] = V[i][j];
            h0[b][c] = V.ct()[j][i];
        }
        h0[b][b] = E[j][j];
    }
}

/*
void Impurity::find_ve(){
    for_Int(i, 0, ni / 2) {
        for_Int(j, 0, nb / 2) {
            V[i][j] = bth.fvb[0][i][j] + bth.fvb[1][i][j];
            V[i][j + nb / 2] = -bth.fvb[2][i][j] + bth.fvb[3][i][j];
            V[i + ni / 2][j] = -bth.fvb[2][i][j] - bth.fvb[3][i][j];
            V[i + ni / 2][j + nb / 2] = -bth.fvb[0][i][j] + bth.fvb[1][i][j];
        }
    }
    V = direct_sum(p.c2u, p.c2u) * V;
    E = direct_sum(bth.fvb[4] + bth.fvb[5], -bth.fvb[4] + bth.fvb[5]);
    // sort_v_and_e();
}
*/


void Impurity::find_ve(){
    V = bth.fvb[0];
    //V = direct_sum(p.c2u, p.c2u) * V;
    if(mm) WRN(NAV(V));
    V = direct_sum(direct_sum(p.impurity_c2u, p.impurity_c2u),direct_sum(p.impurity_c2u, p.impurity_c2u)) * V;
    if(mm) WRN(NAV(V));
    E = bth.fvb[1];
    // sort_v_and_e();
}

void Impurity::sort_v_and_e(){
    VecReal e_temp(E.diagonal());
    MatReal v_temp(V.ct());
    slctsort(e_temp, v_temp);
    E = dmat(e_temp); V = v_temp.ct();
}

void Impurity::update(){
    find_ve();
    set_factor();
    if(mm) WRN(NAV2("oldh0",h0));
    impH = std::make_pair(h0, set_interaction());
    modify_Impdata_for_half_fill(impH);
    if(mm) WRN(NAV2("newh0",impH.first));
}

// four-fermion operator terms for C^+_i C^+_j C_k C_l; 
// C^+_i C^+_j C_k C_l h_inter from [i][l][j][k] to [alpha][eta][beta][gamma]
VecReal Impurity::set_interaction() {
    /*
    Int n = p.norbit;
    VecReal interaction(std::pow(n, 4), 0.);
    // Mat<MatReal> imp_interact(p.norbs, p.norbs, MatReal(p.norbs, p.norbs, 0.));
    MatReal imp_dd_interact(p.norbs, p.norbs,  0.);


    for_Int(b1, 0, p.nband) {// NO double counting term for impurity
        imp_dd_interact[2 * b1][2 * b1 + 1] = p.U;
        for_Int(b2, b1, p.nband) if (b1 != b2) { // same spin orientation
            imp_dd_interact[2 * b1][2 * b2] = p.Uprm - p.jz;
            imp_dd_interact[2 * b1 + 1][2 * b2 + 1] = p.Uprm - p.jz;
        }
        for_Int(b2, 0, p.nband) if (b1 != b2) {
            imp_dd_interact[2 * b1][2 * b2 + 1] = p.Uprm;
        }
    }

    
    if(mm) WRN(NAV(imp_dd_interact));
    for_Int(N_i, 0, p.norbs)for_Int(N_j, 0, p.norbs) {
        // if (imp_dd_interact[N_i][N_j] != 0)
            interaction[SUM_0toX(p.nO2sets, N_i) * std::pow(n, 3) + SUM_0toX(p.nO2sets, N_j) * std::pow(n, 2) + SUM_0toX(p.nO2sets, N_j) * std::pow(n, 1) + SUM_0toX(p.nO2sets, N_i)] = imp_dd_interact[N_i][N_j];

    }
    // if (mm) WRN(NAV5(p.U, p.Uprm ,p.nO2sets, interaction.size(), SUM(interaction[0][0])));
    */
    /*
    Int n = p.norbit;
    Int norb2set = p.nO2sets[0];
    VecReal interaction(std::pow(n, 4), 0.);

    interaction[2 * std::pow(n, 3) + 0 * std::pow(n, 2) + 0 * std::pow(n, 1) + 2] = (p.hundUp - p.hundJ) * 0.5;
    interaction[0 * std::pow(n, 3) + 2 * std::pow(n, 2) + 2 * std::pow(n, 1) + 0] = (p.hundUp - p.hundJ) * 0.5;
    interaction[3 * std::pow(n, 3) + 1 * std::pow(n, 2) + 1 * std::pow(n, 1) + 3] = (p.hundUp - p.hundJ) * 0.5;
    interaction[1 * std::pow(n, 3) + 3 * std::pow(n, 2) + 3 * std::pow(n, 1) + 1] = (p.hundUp - p.hundJ) * 0.5;

    interaction[(2+norb2set) * std::pow(n, 3) + (0+norb2set) * std::pow(n, 2) + (0+norb2set) * std::pow(n, 1) + (2+norb2set)] = (p.hundUp - p.hundJ) * 0.5;
    interaction[(0+norb2set) * std::pow(n, 3) + (2+norb2set) * std::pow(n, 2) + (2+norb2set) * std::pow(n, 1) + (0+norb2set)] = (p.hundUp - p.hundJ) * 0.5;
    interaction[(3+norb2set) * std::pow(n, 3) + (1+norb2set) * std::pow(n, 2) + (1+norb2set) * std::pow(n, 1) + (3+norb2set)] = (p.hundUp - p.hundJ) * 0.5;
    interaction[(1+norb2set) * std::pow(n, 3) + (3+norb2set) * std::pow(n, 2) + (3+norb2set) * std::pow(n, 1) + (1+norb2set)] = (p.hundUp - p.hundJ) * 0.5;

    interaction[0 * std::pow(n, 3) + (0+norb2set) * std::pow(n, 2) + (0+norb2set) * std::pow(n, 1) + 0] = p.hubbU * 0.5;
    interaction[1 * std::pow(n, 3) + (1+norb2set) * std::pow(n, 2) + (1+norb2set) * std::pow(n, 1) + 1] = p.hubbU * 0.5;
    interaction[2 * std::pow(n, 3) + (2+norb2set) * std::pow(n, 2) + (2+norb2set) * std::pow(n, 1) + 2] = p.hubbU * 0.5;
    interaction[3 * std::pow(n, 3) + (3+norb2set) * std::pow(n, 2) + (3+norb2set) * std::pow(n, 1) + 3] = p.hubbU * 0.5;

    interaction[(0+norb2set) * std::pow(n, 3) + 0 * std::pow(n, 2) + 0 * std::pow(n, 1) + (0+norb2set)] = p.hubbU * 0.5;
    interaction[(1+norb2set) * std::pow(n, 3) + 1 * std::pow(n, 2) + 1 * std::pow(n, 1) + (1+norb2set)] = p.hubbU * 0.5;
    interaction[(2+norb2set) * std::pow(n, 3) + 2 * std::pow(n, 2) + 2 * std::pow(n, 1) + (2+norb2set)] = p.hubbU * 0.5;
    interaction[(3+norb2set) * std::pow(n, 3) + 3 * std::pow(n, 2) + 3 * std::pow(n, 1) + (3+norb2set)] = p.hubbU * 0.5;

    interaction[2 * std::pow(n, 3) + (0+norb2set) * std::pow(n, 2) + (0+norb2set) * std::pow(n, 1) + 2] = p.hundUp * 0.5;
    interaction[0 * std::pow(n, 3) + (2+norb2set) * std::pow(n, 2) + (2+norb2set) * std::pow(n, 1) + 0] = p.hundUp * 0.5;
    interaction[3 * std::pow(n, 3) + (1+norb2set) * std::pow(n, 2) + (1+norb2set) * std::pow(n, 1) + 3] = p.hundUp * 0.5;
    interaction[1 * std::pow(n, 3) + (3+norb2set) * std::pow(n, 2) + (3+norb2set) * std::pow(n, 1) + 1] = p.hundUp * 0.5;

    interaction[(2+norb2set) * std::pow(n, 3) + 0 * std::pow(n, 2) + 0 * std::pow(n, 1) + (2+norb2set)] = p.hundUp * 0.5;
    interaction[(0+norb2set) * std::pow(n, 3) + 2 * std::pow(n, 2) + 2 * std::pow(n, 1) + (0+norb2set)] = p.hundUp * 0.5;
    interaction[(3+norb2set) * std::pow(n, 3) + 1 * std::pow(n, 2) + 1 * std::pow(n, 1) + (3+norb2set)] = p.hundUp * 0.5;
    interaction[(1+norb2set) * std::pow(n, 3) + 3 * std::pow(n, 2) + 3 * std::pow(n, 1) + (1+norb2set)] = p.hundUp * 0.5;
    if (mm) WRN(NAV6(p.hubbU, p.hundUp ,p.hundJ ,p.nO2sets, interaction.size(), SUM(interaction)));
    for_Int(i, 0, n) {
        for_Int(j, 0, n) {
            for_Int(k, 0, n) {
                for_Int(l, 0, n) {
                    if(interaction[i* std::pow(n, 3)+j*std::pow(n, 2)+k*std::pow(n, 1)+l]!=0.){
                        if(mm) WRN(NAV5(i,j,k,l,interaction[i* std::pow(n, 3)+j*std::pow(n, 2)+k*std::pow(n, 1)+l]));
                    }
                }
            }
        }
    }
    */
    Int n = p.norbit;
    VecReal interaction(std::pow(n, 4), 0.);

    interaction[(ni/4+2*nbx+0) * std::pow(n, 3) + 0 * std::pow(n, 2) + 0 * std::pow(n, 1) + (ni/4+2*nbx+0)] = (p.hundUp - p.hundJ) * 0.5;
    interaction[0 * std::pow(n, 3) + (ni/4+2*nbx+0) * std::pow(n, 2) + (ni/4+2*nbx+0) * std::pow(n, 1) + 0] = (p.hundUp - p.hundJ) * 0.5;
    interaction[(ni/4+2*nbx+1) * std::pow(n, 3) + 1 * std::pow(n, 2) + 1 * std::pow(n, 1) + (ni/4+2*nbx+1)] = (p.hundUp - p.hundJ) * 0.5;
    interaction[1 * std::pow(n, 3) + (ni/4+2*nbx+1) * std::pow(n, 2) + (ni/4+2*nbx+1) * std::pow(n, 1) + 1] = (p.hundUp - p.hundJ) * 0.5;

    interaction[(3*(ni/4)+2*nbx+2*nbz+2*nbx+0) * std::pow(n, 3) + (ni/2+2*nbx+2*nbz+0) * std::pow(n, 2) + (ni/2+2*nbx+2*nbz+0) * std::pow(n, 1) + (3*(ni/4)+2*nbx+2*nbz+2*nbx+0)] = (p.hundUp - p.hundJ) * 0.5;
    interaction[(ni/2+2*nbx+2*nbz+0) * std::pow(n, 3) + (3*(ni/4)+2*nbx+2*nbz+2*nbx+0) * std::pow(n, 2) + (3*(ni/4)+2*nbx+2*nbz+2*nbx+0) * std::pow(n, 1) + (ni/2+2*nbx+2*nbz+0)] = (p.hundUp - p.hundJ) * 0.5;
    interaction[(3*(ni/4)+2*nbx+2*nbz+2*nbx+1) * std::pow(n, 3) + (ni/2+2*nbx+2*nbz+1) * std::pow(n, 2) + (ni/2+2*nbx+2*nbz+1) * std::pow(n, 1) + (3*(ni/4)+2*nbx+2*nbz+2*nbx+1)] = (p.hundUp - p.hundJ) * 0.5;
    interaction[(ni/2+2*nbx+2*nbz+1) * std::pow(n, 3) + (3*(ni/4)+2*nbx+2*nbz+2*nbx+1) * std::pow(n, 2) + (3*(ni/4)+2*nbx+2*nbz+2*nbx+1) * std::pow(n, 1) + (ni/2+2*nbx+2*nbz+1)] = (p.hundUp - p.hundJ) * 0.5;

    interaction[0 * std::pow(n, 3) + (ni/2+2*nbx+2*nbz+0) * std::pow(n, 2) + (ni/2+2*nbx+2*nbz+0) * std::pow(n, 1) + 0] = p.hubbU * 0.5;
    interaction[1 * std::pow(n, 3) + (ni/2+2*nbx+2*nbz+1) * std::pow(n, 2) + (ni/2+2*nbx+2*nbz+1) * std::pow(n, 1) + 1] = p.hubbU * 0.5;
    interaction[(ni/4+2*nbx+0) * std::pow(n, 3) + (3*(ni/4)+2*nbx+2*nbz+2*nbx+0) * std::pow(n, 2) + (3*(ni/4)+2*nbx+2*nbz+2*nbx+0) * std::pow(n, 1) + (ni/4+2*nbx+0)] = p.hubbU * 0.5;
    interaction[(ni/4+2*nbx+1) * std::pow(n, 3) + (3*(ni/4)+2*nbx+2*nbz+2*nbx+1) * std::pow(n, 2) + (3*(ni/4)+2*nbx+2*nbz+2*nbx+1) * std::pow(n, 1) + (ni/4+2*nbx+1)] = p.hubbU * 0.5;

    interaction[(ni/2+2*nbx+2*nbz+0) * std::pow(n, 3) + 0 * std::pow(n, 2) + 0 * std::pow(n, 1) + (ni/2+2*nbx+2*nbz+0)] = p.hubbU * 0.5;
    interaction[(ni/2+2*nbx+2*nbz+1) * std::pow(n, 3) + 1 * std::pow(n, 2) + 1 * std::pow(n, 1) + (ni/2+2*nbx+2*nbz+1)] = p.hubbU * 0.5;
    interaction[(3*(ni/4)+2*nbx+2*nbz+2*nbx+0) * std::pow(n, 3) + (ni/4+2*nbx+0) * std::pow(n, 2) + (ni/4+2*nbx+0) * std::pow(n, 1) + (3*(ni/4)+2*nbx+2*nbz+2*nbx+0)] = p.hubbU * 0.5;
    interaction[(3*(ni/4)+2*nbx+2*nbz+2*nbx+1) * std::pow(n, 3) + (ni/4+2*nbx+1) * std::pow(n, 2) + (ni/4+2*nbx+1) * std::pow(n, 1) + (3*(ni/4)+2*nbx+2*nbz+2*nbx+1)] = p.hubbU * 0.5;

    interaction[(ni/4+2*nbx+0) * std::pow(n, 3) + (ni/2+2*nbx+2*nbz+0) * std::pow(n, 2) + (ni/2+2*nbx+2*nbz+0) * std::pow(n, 1) + (ni/4+2*nbx+0)] = p.hundUp * 0.5;
    interaction[0 * std::pow(n, 3) + (3*(ni/4)+2*nbx+2*nbz+2*nbx+0) * std::pow(n, 2) + (3*(ni/4)+2*nbx+2*nbz+2*nbx+0) * std::pow(n, 1) + 0] = p.hundUp * 0.5;
    interaction[(ni/4+2*nbx+1) * std::pow(n, 3) + (ni/2+2*nbx+2*nbz+1) * std::pow(n, 2) + (ni/2+2*nbx+2*nbz+1) * std::pow(n, 1) + (ni/4+2*nbx+1)] = p.hundUp * 0.5;
    interaction[1 * std::pow(n, 3) + (3*(ni/4)+2*nbx+2*nbz+2*nbx+1) * std::pow(n, 2) + (3*(ni/4)+2*nbx+2*nbz+2*nbx+1) * std::pow(n, 1) + 1] = p.hundUp * 0.5;

    interaction[(3*(ni/4)+2*nbx+2*nbz+2*nbx+0) * std::pow(n, 3) + 0 * std::pow(n, 2) + 0 * std::pow(n, 1) + (3*(ni/4)+2*nbx+2*nbz+2*nbx+0)] = p.hundUp * 0.5;
    interaction[(ni/2+2*nbx+2*nbz+0) * std::pow(n, 3) + (ni/4+2*nbx+0) * std::pow(n, 2) + (ni/4+2*nbx+0) * std::pow(n, 1) + (ni/2+2*nbx+2*nbz+0)] = p.hundUp * 0.5;
    interaction[(3*(ni/4)+2*nbx+2*nbz+2*nbx+1) * std::pow(n, 3) + 1 * std::pow(n, 2) + 1 * std::pow(n, 1) + (3*(ni/4)+2*nbx+2*nbz+2*nbx+1)] = p.hundUp * 0.5;
    interaction[(ni/2+2*nbx+2*nbz+1) * std::pow(n, 3) + (ni/4+2*nbx+1) * std::pow(n, 2) + (ni/4+2*nbx+1) * std::pow(n, 1) + (ni/2+2*nbx+2*nbz+1)] = p.hundUp * 0.5;
    if (mm) WRN(NAV6(p.hubbU, p.hundUp ,p.hundJ ,p.nO2sets, interaction.size(), SUM(interaction)));
    for_Int(i, 0, n) {
        for_Int(j, 0, n) {
            for_Int(k, 0, n) {
                for_Int(l, 0, n) {
                    if(interaction[i* std::pow(n, 3)+j*std::pow(n, 2)+k*std::pow(n, 1)+l]!=0.){
                        if(mm) WRN(NAV5(i,j,k,l,interaction[i* std::pow(n, 3)+j*std::pow(n, 2)+k*std::pow(n, 1)+l]));
                    }
                }
            }
        }
    }
    return interaction;
}

void Impurity::modify_Impdata_for_half_fill(Impdata& impH_i){
    //! modify the non-interacting part of impurity Hamiltonian
    /*
	MatReal& h0 = impH_i.first;
	Int norb2set = p.nO2sets[0];
	for_Int(i, 0, p.norg_sets) {
		if(p.nband > 1)h0[i * norb2set][i * norb2set] -= p.U * 0.5 + p.Uprm * 0.5 + (p.Uprm - p.jz) * 0.5;
		else if(p.nband == 1)h0[i * norb2set][i * norb2set] -= p.U * 0.5;
        else ERR("impurity input is wrong");
	}
    */
    /*
    MatReal& h0 = impH_i.first;
	Int norb2set = p.nO2sets[0];
    Int impn = norb2set - p.nbath/p.norg_sets;
    for_Int(i, 0, p.norg_sets) {
        for_Int(j, 0, impn){
            h0[i * norb2set+j][i * norb2set+j] -= p.hubbU * 0.5 + p.hundUp * 0.5 + (p.hundUp - p.hundJ) * 0.5;
        }
    }
    */
    MatReal& h0 = impH_i.first;
	h0[0][0] -= p.hubbU * 0.5 + p.hundUp * 0.5 + (p.hundUp - p.hundJ) * 0.5;
    h0[1][1] -= p.hubbU * 0.5 + p.hundUp * 0.5 + (p.hundUp - p.hundJ) * 0.5;
    h0[ni/4+2*nbx+0][ni/4+2*nbx+0] -= p.hubbU * 0.5 + p.hundUp * 0.5 + (p.hundUp - p.hundJ) * 0.5;
    h0[ni/4+2*nbx+1][ni/4+2*nbx+1] -= p.hubbU * 0.5 + p.hundUp * 0.5 + (p.hundUp - p.hundJ) * 0.5;
    h0[ni/2+2*nbx+2*nbz+0][ni/2+2*nbx+2*nbz+0] -= p.hubbU * 0.5 + p.hundUp * 0.5 + (p.hundUp - p.hundJ) * 0.5;
    h0[ni/2+2*nbx+2*nbz+1][ni/2+2*nbx+2*nbz+1] -= p.hubbU * 0.5 + p.hundUp * 0.5 + (p.hundUp - p.hundJ) * 0.5;
    h0[3*(ni/4)+2*nbx+2*nbz+2*nbx+0][3*(ni/4)+2*nbx+2*nbz+2*nbx+0] -= p.hubbU * 0.5 + p.hundUp * 0.5 + (p.hundUp - p.hundJ) * 0.5;
    h0[3*(ni/4)+2*nbx+2*nbz+2*nbx+1][3*(ni/4)+2*nbx+2*nbz+2*nbx+1] -= p.hubbU * 0.5 + p.hundUp * 0.5 + (p.hundUp - p.hundJ) * 0.5;
}

