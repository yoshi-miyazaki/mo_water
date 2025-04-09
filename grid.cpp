#include "./grid.h"

mo_system::mo_system(int N, double z1){

    double z0 = 0.;
    
    z.resize(0., N);     P.resize(0., N);
    T.resize(0., N);     phi.resize(0., N);
    rho.resize(0., N);   rhos.resize(0., N);  rhol.resize(0., N);
    Tsol.resize(0., N);  Tliq.resize(0., N);  Trheo.resize(0., N);

    /* set-up z-grid [m] & pressure [Pa] */
    double dz = (z1-z0)/(N-1);
    for (int i=0; i<N; i++){
	z[i] = z0 + dz*i;
    }
    for (int i=0; i<(N-1); i++){
	rho[i] = rho0 * pow(1+K0d/K0*P[i], 1./K0d); 
	P[i+1] = P[i] + rho[i]*g*dz;
    }
    rho[N-1]   = rho0 * pow(1+K0d/K0*P[N-1], 1./K0d); 

    /* solidus & liquidus */
    for (int i=0; i<N; i++){
	Tsol[i] = 1661.2*pow(P[i]/1.336e9 + 1., 1./7.437);
	Tliq[i] = 2182.1*pow(P[i]/6.594e9 + 1., 1./5.374);

	Trheo[i] = Tsol[i]*0.4 + Tliq[i]*0.6;
    }
}

void mo_system::calc_adiabat(double Tpot){
    double dz = z[1] - z[0];
    
    /* assume an adibatic temperature profile
       w/ a potential temperature = Tpot */
    T[0] = Tpot;
    for (int i=0; i<((int)T.size()-1); i++){
	double alph = alph0 * pow(1+K0d/K0*P[i], (1.-K0d)/K0d);
	
	double grad = calc_grad(i, alph, T[i]);
	T[i+1] = T[i] + grad*(z[i+1]-z[i]);
	
	/* below the rheological transition depth: 
	   assume that the temperature doesn't change from a previous step 
	double phiz = calc_phi(T[i+1], Tsol[i+1], Tliq[i+1]);
	if (phiz <= 0.401){
	    for (int j=i; j<(int)T.size(); j++){T[j] = Trheo[j];}
	    break;
	    }*/
    }
    
}
double mo_system::calc_grad(int i, double alph, double Tin){
    double T0 = Tin, phi0 = calc_phi(T0, Tsol[i], Tliq[i]);
    phi[i] = phi0;

    if (phi0<=0 or phi0>=1){ return alph*T[i]*g/Cp; }
    
    double T1 = T0 + (alph*T[i]*g/Cp)*(z[i+1]-z[i]);
    
    double alph_mod = alph0 + drho/rho0/(Tliq[i]-Tsol[i]);
    double Cp_mod   = Cp    + dH/(Tliq[i]-Tsol[i]);
    
    return alph_mod*T[i]*g/Cp_mod;
}
double mo_system::calc_dT(int i, double alph, double T0, double phi0, double TA){
    return 0.;
}

double mo_system::calc_phi(double Tin, double Pin){
    /* 
       run Gibbs free energy min 
       and
       calculate volume fraction of melt
       ... applicable ONLY for the MgO-FeO-SiO2 ternary system 
    */
    MoleculeData_G   slist(list_txt, Tin, Pin);
    massBalance      massbo(slist);
    Matrix<double>   massm  = massbo.get_massBalance().transpose();
    
    /* reassure n_melt & n_solid are stored correctly */
    tensor1d<double> ntotl = get_totalC();
    tensor1d<int>    phase = slist.getphase();
    n_melt = 0; n_solid = 0;
    for (int j=0; j<m_comp; j++){
        if (phase[j] == 1){ n_melt[j]  = ntotl[j];}
        else              { n_solid[j] = ntotl[j];}
    }
    
    tensor1d<double> e_mel = massm*n_melt, e_sol = massm*n_solid;
    double v_mel =(e_mel[0]*11.3 + e_mel[1]*22.67 + e_mel[2]*12.5)*1.03;
    double v_sol = e_sol[0]*11.3 + e_sol[1]*22.67 + e_sol[2]*12.5;
    //cout << "mfrac: " << v_mel << " " << v_sol << " " << e_mel[0] << " " << e_mel[1];
    //cout << " " << e_mel[2] << "/" << e_sol[0] << " " << e_sol[1] << " " << e_sol[2] << endl;
    
    return v_mel/(v_mel+v_sol);



}

void mo_system::next(double t, double dt, double Tsurf){

    /* depth of rheologically liquid layer */
    int irheo = (int)T.size()-1;
    for (int i=0; i<(int)T.size(); i++){
	if (T[i] <= Trheo[i]){
	    irheo = i; break;
	    cout << irheo << endl;
	}
    }

    /* mass of rheologically liquid layer */
    double MMO = 0.;
    for (int i=0; i<irheo; i++){
	double rtop = rE - z[i], rbot = rE - z[i+1];
	MMO += 4./3*M_PI*(rtop*rtop*rtop - rbot*rbot*rbot) * rho[i];
    }
    
    double CMO = MMO*Cp;

    /* heat flux */
    double nu = 100, Rac = 1000, k = 3.3;
    double Ra = alph0*rho[0]*g*(T[0]-Tsurf)*(z[irheo]*z[irheo]*z[irheo]) / (kappa*nu);

    double Fconv = k*(T[0]-Tsurf)/z[irheo] * pow(Ra/Rac, 1./3);
    
    T[0] -= (4*M_PI*rE*rE)*Fconv * dt / CMO;
    cout << t/yr2sec << "\t" << z[irheo]/1e3 << "\t" << T[0] << endl;
    if (isnan(T[0])){ exit(0);}

    /* adiabat */
    calc_adiabat(T[0]);
}

void mo_system::output(string file_out){

    /* set file output & value delimeter */
    ofstream fout(file_out, ios::trunc);
    string dlr = "\t";

    for (int i=0; i<(int)T.size(); i++){
	fout << z[i]/1e3 << dlr << T[i] << dlr << phi[i] << dlr << Tsol[i] << dlr << Tliq[i] << dlr << Trheo[i] << endl;
    }
    fout.close();
}
