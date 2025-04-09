/*
  mo_system.cpp
  - collection of grid for magma ocean solidification
  
  modified by Yoshi on Dec 6, 2022
*/

#include "gcell.h"
#include <float.h>

extern const int is_settle;

/* magma_ocean class ---------------------------------------------------
   ... 
   this object is a collection of object "gcell"
   
   not only is the collection of grid cell,
   it contains the information about
   
   1. surface temperature
   ... fyi, the top surface stores potentaial temperature of the mantle
   NOT the surface temperature
   2. core temperature
   ... again, the bottom grid has different temperature from core T
   3. radius of rigid boundary layer
   ... below which melt fraction becomes smaller than 0.4

*/
magma_ocean::magma_ocean(const int& n0, const double& rmin, const double& rmax, 
                         const double& Tpotl, const initcomp& obj_init){
    /* 
       construct collection of grid-cell "gcell"
       ... with the following information
       
       1. n0   : num. of "gcell" 
       2. rmin : bottom  radius of magma ocean
       3. rmax : surface radius of magma ocean 
       4. Tpotl: initial potential temperature
       5. obj_init: object "initcomp" containing initial composition & list of species 
    */
    
    n = n0;   magma.resize(n0); isep = 0; 
    
    double     dr = (rmax - rmin)/(n-1);
    double     T  = Tpotl;
    double     P  = 0;      /* assume that MO reaches the surface */
    string     list_species = obj_init.getlist();
    tensor1d<double> n_init = obj_init.getmole();
    if (is_compact == 1){ v_perc.resize(0.0, n); }
    
    Tsurf = 1500.;
    
    for (int i=(n-1); i>=0; i--){
        double r  = rmin + dr*i;
        double rhom = calc_density_BM(P);
        double dP   = rhom*g*dr;
        tensor1d<double>  n_here = n_init*square(r/rmax);
        gcell  thisg(r, T, P, dP, n_here, list_species);
        magma[i] = thisg;
        magma[i].setrho(rhom);
        magma[i].setrhos(0.0);
        magma[i].setrhol(0.0);
        // cout << i << "  " << n_here[9] << endl;
        
        int div = 100;
        for (int j=div; j>=0; j--){
            r -= dr/div;
            rhom = calc_density_BM(P);
            dP = rhom*g*(dr/div);
            P += dP;
        }
        //cout << r/1000 << "  " << P/1e9 << endl;
        
    }

    /* prepare staggered grid */
    r_stag.resize(0.0, n-1);
    for (int i=0; i<(n-1); i++){
	r_stag[i] = (magma[i+1].getr() + magma[i].getr()) * 0.5;
    }
    
    cout << "done" << endl;
    therm_structure(Tpotl);  /* solve for whole magma ocean tempeature
                                gradient assmuing adiabat gradient */
    cout << "object magma_ocean, constrcuted (mo_system.cpp) " << endl;
}
double magma_ocean::calc_density_BM(double P){
    double K0d = 4., K = 120e9;
    return 3600 * pow(1.0 + K0d*P/K, 1./K0d);
}
double magma_ocean::rigid_boundary(){
    /* find the depth below which the layer becomes rheologicaly rigid */
    rrigid = magma[0].getr();
    for (int i=(n-1); i>=0; i--){
        if (magma[i].melt_fraction() < 0.4){
            cout << "rigid boundary: " << i << " - " << magma[i].getr()/1e3 << " km from center" << endl;
            rrigid = magma[i].getr();
            isep = i+1;
            break;
        }
    }
    return rrigid;
}
void magma_ocean::therm_structure(double Tpotl){
    /* given the mantle potential tempeature, solve for the temperature structure
       of magma ocean up to the depth of r_rigid */
    double T  = Tpotl, dT = 0.0;
    
    /* rigid magma ocean region does NOT follow adiabat gradient... */
    for (int i=(n-1); i>=isep; i--){
        cout << "At height " << i << " -- T = " << setw(7) << T;
        cout << " -> dT = " << setw(7) << dT << "  ";
        T += dT;
        
        magma[i].setT(T);     /* set T calced from adiabat gradient */
        magma[i].Gibbsmin_CG();
        
        /* T & P for the next grid */
        double dP = magma[i].getdP();
        dT = magma[i].adiabat()*dP;   /* adiabat */
        
        /* b/c dT is a critical part of this model
           and yet is based on a very unstable calculation, 
           the results are double checked: */
        double mf   = magma[i].melt_fraction();
        double mf1  = 0.0;
        double plus = 0.;
        if (i != (n-1)){ mf1  = magma[i+1].melt_fraction(); }
        if (is_settle == 1){
            while (dT<5 or dT>150){
                plus++;
                dT= magma[i].recalc_adiabat(plus)*dP;
                cout<<"Rev: dT = "<<dT<<endl;
            }
        }else{
            while ((i<30 and (mf1-mf) > 0.025) or (dT<5 or dT>150)){
                plus++;
                dT= magma[i].recalc_adiabat(plus)*dP;
                cout<<"Rev: dT = "<<dT<<endl;
            }
        }
        
        cout << "P = " << setw(7) << magma[i].getP()/1e9 << " -phi: " << mf << endl;
    }

    for (int i=(isep-1); i>=0; i--){
        cout << "At height " << i << " -- T = " << setw(7) << magma[i].getT() << endl;
	magma[i].Gibbsmin_CG();
    }
}
double magma_ocean::heat_capacity(double rbot, double rtop){
    /* calculate heat capacity between rbot and rtop */
    /* find the corresponding grid no. */
    int ibot = 0, itop = 0;
    for (int i=0; i<n; i++){ if (magma[i].getr() >= rbot){ ibot = i; break;} }
    for (int i=0; i<n; i++){ if (magma[i].getr() >= rtop){ itop = i; break;} }
    cout << "heat region: " << ibot << " - to " << itop << endl;
    cout << "heat radius: " << rbot << " - to " << rtop << endl;
    
    double Mm = 0, Cm = 0;
    for (int i=ibot; i<itop; i++){
        double ra  = magma[i].getr();
        double rb  = magma[i+1].getr();
        double rho = magma[i].getrho();
        double dM  = rho*(4./3*M_PI*(rb*rb*rb-ra*ra*ra));
        double dCp = dM*magma[i].getCp();
        
        Mm += dM;  Cm += dCp;
    }
    cout << "Mass of magma: " << Mm << endl;
    return Cm;
}
void magma_ocean::next(double dt){
    /* existence of rheologicaly rigid layer */
    double rd    = rigid_boundary();
    double rsurf = magma[n-1].getr();
    double rcore = magma[0].getr();
    cout << "Tsurf: "<< Tsurf << " , isep: " << isep << endl;
    
    //double L  = rsurf - rcore;  /* whole depth of magma ocean */
    double Lm = rsurf - rd;     /* depth of soft  magma ocean */
    double Lr = rd - rcore;     /* depth of rigid magma ocean */
    
    if (is_settle == 1){ grain_settle(); }
    if (is_compact == 1){ compact(dt); }
    
    /* potential & base temperature */
    double Tpotl = magma[n-1].getT();
    double Tbase = magma[0].getT();
    double Cpmagma = heat_capacity(rd, rsurf);
    
    /* Rayleigh number of magma ocean & surface heat flux */
    double kappa = 1.0e-6, nu = 10./3300, alpha = 3.3e-5;
    double Ra    = alpha*g*(Tpotl-Tsurf)*(Lm*Lm*Lm)/(kappa*nu);
    cout << "Rayleigh: " << Ra << " Tpotl= "<<Tpotl<<" Lm="<<Lm<<endl;
    cout << "Tsurf: "<< Tsurf <<" " << alpha<< endl;
    double Fsurf = 0.089*(Tpotl-Tsurf)/Lm*pow(Ra,1.0/3);
    Fsurf *= 4*pi*(rsurf*rsurf);
    cout << "Fsurf: " << Fsurf << endl;
    
    /* evolution of core */
    double Cpcore = Mcore*CpFe;
    /* the extraction of heat from the core depends largely on
       whether rheologicaly rigid layer forms or not. 
       1. when L_rigid == 0, Fcore = convective heat flux by mantle */
    if (Lr == 0){
        double Fcore = 0.089*(Tcore-Tbase)/Lm*pow(Ra,1.0/3);
        Fcore *= 4*M_PI*(rcore*rcore);
        Tcore -= Fcore*dt/Cpcore;
        Tpotl += (Fcore - Fsurf)*dt/Cpmagma;
        
        cout << "Cpmagma: " << Cpmagma << endl;
        cout << "Tcore: "  << Tcore << " , " << Fcore*dt/Cpcore << endl;
    }
    /* 2. when L_ridig > 0, Fcore = 0, because of slow convection */
    else{
        Tcore -= 0;
        Tpotl += (-1.*Fsurf)*dt/Cpmagma;
    }
    therm_structure(Tpotl);  /* solve for temperature grad of soft magma ocean
                                assmuing adiabat */

    int div = 50;
    for (int j=-0; j<div; j++){
	solid_convection(dt/div);
    }

}
void magma_ocean::solid_convection(double dt){
    double dr = magma[1].getr() - magma[0].getr();

    /* store temperture */
    tensor1d<double> T(0.0, n);
    for (int i=n; i>=0; i--){ T[i] = magma[i].getT(); }
    
    /* calc temperture gradient */
    tensor1d<double> dTdr(   0.0, n);
    tensor1d<double> dTdr_ad(0.0, n);
    for (int i=isep; i>=0; i--){
	double rho = magma[i].getrho();
	dTdr[i]    = (T[i]-T[i+1])/dr;
	dTdr_ad[i] = magma[i].adiabat()*(rho*g);
    }
    dTdr[n-1] = (T[n-2]-T[n-1])/dr;
    dTdr_ad[n-1] = (T[n-2]-T[n-1])/dr;
    
    /* calc superadiabaticity */
    tensor1d<double> superad(0.0, n);
    for (int i=isep; i>=0; i--){
        superad[i] = dTdr[i] - dTdr_ad[i];
	if (superad[i] < 0) superad[i] = 0.;
    }

    /* estimate viscosity */
    tensor1d<double> mu(0.0, n);
    for (int i=isep; i>=0; i--){
	double phi = magma[i].melt_fraction();
	mu[i] = 1e19 * exp(-26 * phi);
    }

    /* estimate effective thermal diffusivity */
    double Lrheo = rrigid - magma[0].getr();
    if (Lrheo > 100e3) Lrheo = 100e3;
    tensor1d<double> kappah(0.0, n);
    for (int i=isep; i>=0; i--){
	double rho = magma[i].getrho();
	kappah[i] = 2e-5*9.8*(Lrheo*Lrheo*Lrheo*Lrheo) / (18*mu[i]/rho) * superad[i];

	/* in order to avoid numerical instability,
	   cap the kappah*/
	if (kappah[i] > 3.){ kappah[i] = 3.; }
    }

    /* solve for evolution */
    tensor1d<double> RHS(0.0, n);
    for (int i=isep; i>=1; i--){
	RHS[i] = - (r_stag[i]*r_stag[i]) * kappah[i]   * CpSi * superad[i]
	    + (r_stag[i-1]*r_stag[i-1])  * kappah[i-1] * CpSi * superad[i-1];
    }
    RHS[0] = -(r_stag[0]*r_stag[0]) * kappah[0] * CpSi * superad[0];

    for (int i=isep; i>=0; i--){
	double r  = magma[i].getr();
	double Cp = magma[i].getCp();
	RHS[i] *= (dt/(dr * r*r * Cp));
    }
    
    /* set temperture */
    tensor1d<double> Tnew = T+RHS, Tlow = T, Thigh = T;
    for (int i=1; i<=isep; i++){
	Tlow[i]  = T[i+1] + dTdr_ad[i]   * dr;
	Thigh[i] = T[i-1] - dTdr_ad[i-1] * dr;
	
	if (Tnew[i] < Tlow[i]) { Tnew[i] = Tlow[i];  cout << " ** low "  << i << endl; }
	if (Tnew[i] > Thigh[i]){ Tnew[i] = Thigh[i]; cout << " ** high " << i << endl; }
	magma[i].setT(Tnew[i]);

	cout << i << " -- " << kappah[i] << " \t " << RHS[i] << "\t" << Tnew[i] << "\t" << dTdr[i] << " / " << dTdr_ad[i] << endl;
    }
}
void magma_ocean::compact(double dt){
    int m_comp = magma[0].get_meltC().size();
    tensor1d<double> mass_spec = magma[0].get_masvec();
    
    /* compact the rigid layer */
    double r = rigid_boundary();    /* <- set isep here */
    tensor1d<double>  drho(0.0,   isep);
    tensor1d<double>  tau_d(0.0,  isep);
    v_perc = 0;

    /* 1. first calculate percolation velocity... */
    //#pragma omp parallel for
    for (int i=0; i<n; i++){
        /* calculate solid and melt density */
        double Ps = magma[i].getP(),  Ts = magma[i].getT();
        tensor1d<double> tot = magma[i].get_totalC();
        tensor1d<double> sol_only(0.0, m_comp-3), liq_only(0.0, 3);
        for (int j=0; j<(int)sol_only.size(); j++){ sol_only[j] = tot[j]; }
        for (int j=0; j<(int)liq_only.size(); j++){ liq_only[j] = tot[j+7];}
        
        gcell  gsol(0.0, Ts, Ps, 0.0, sol_only, "spec_sol_only.txt");
        gcell  gliq(0.0, Ts, Ps, 0.0, liq_only, "spec_liq_only.txt");
        gsol.Gibbsmin_CG();  gliq.Gibbsmin_CG();
        
        double rhos = gsol.getrho();   magma[i].setrhos(rhos);
        double rhol = gliq.getrho();   magma[i].setrhol(rhol);
        cout << i << "  " << rhos << " " << rhol << " ";
        cout << (sol_only[3]+sol_only[5])/(sol_only[3]+sol_only[4]+sol_only[5]+sol_only[6]);
        cout << "  " << liq_only[0]/(liq_only[0]+liq_only[1]) << endl;

        if (i>=isep){ continue; }
        /* calculate Darcy flux */
        double mf = magma[i].melt_fraction(), D = 1e-2;
        double k = 1./150*mf*mf*mf*square(D/(1-mf)), mu = 10;
        double q = k/mu*(rhol-rhos)*g;

        //#pragma omp critical
        v_perc[i] = q/mf;
        //#pragma omp critical
        drho[i]   = rhol-rhos;
    }

    /* calculate melt density for the soft layer as well! */
    for (int i=isep; i<n; i++){
        double Ps = magma[i].getP(),  Ts = magma[i].getT();
        tensor1d<double> tot = magma[i].get_totalC();
        tensor1d<double> sol_only(0.0, m_comp-3), liq_only(0.0, 3);
        for (int j=0; j<(int)sol_only.size(); j++){ sol_only[j] = tot[j]; }
        for (int j=0; j<(int)liq_only.size(); j++){ liq_only[j] = tot[j+7];}
        
        gcell  gsol(0.0, Ts, Ps, 0.0, sol_only, "spec_sol_only.txt");
        gcell  gliq(0.0, Ts, Ps, 0.0, liq_only, "spec_liq_only.txt");
        gsol.Gibbsmin_CG();  gliq.Gibbsmin_CG();
        
        double rhos = gsol.getrho();   magma[i].setrhos(rhos);
        double rhol = gliq.getrho();   magma[i].setrhol(rhol);
    }
    
    /* avoid melt piling at particular depth */
    for (int i=1; i<isep; i++){
        if (std::isnan(v_perc[i]) and v_perc[i-1]<0)         { v_perc[i] = v_perc[i-1]; }
        if (std::isnan(v_perc[i]) and v_perc[i-1]>0 and i>30){ v_perc[i] = v_perc[i+1]; }
    }
    
    /* transport melt */
    cout << "ratio: " << endl;
    bool anyupward = false;
    double dz = magma[1].getr() - magma[0].getr();
    for (int i=0; i<isep; i++){
        double           r  = v_perc[i]*dt/dz;
        tensor1d<double> nm = magma[i].get_meltC();
        tensor1d<double> ns = magma[i].get_solidC();
        
        tensor1d<double> transport = nm*abs(r);
        double tmass = transport*mass_spec, r_compensate;

        /* for heat flux */
        double dP = magma[i].getdP();
        /* b/c dT is a critical part of this model
           and yet is based on a very unstable calculation, 
           the results are double checked: */
        double mf   = magma[i].melt_fraction();
        double mf1  = 0.0;
        double plus = 0.;
        if (i != (n-1)){ mf1  = magma[i+1].melt_fraction(); }
        
        int itrans;
        if (r>0 and i>0){
            if (r>1){ r = 1.; }
            //if (r<1e-4){ continue; }
            itrans = i-1;

            tensor1d<double> nm1 = magma[itrans].get_meltC();
            tensor1d<double> ns1 = magma[itrans].get_solidC();
            double solid_mass   = ns1*mass_spec;
            r_compensate = tmass/solid_mass;
            
            if (r_compensate > 1){ r /= r_compensate;  r_compensate = 1.; }
            if (solid_mass == 0) { continue; }

            nm1 += nm*r;    ns  += ns1*r_compensate;
            nm  *= (1-r);   ns1 *= (1-r_compensate);
            
            magma[i].set_meltC(nm);    magma[itrans].set_meltC(nm1);
            magma[i].set_solidC(ns);   magma[itrans].set_solidC(ns1);
            cout << i << "  " << r << " comp: " << r_compensate << "  --  ";

            /* thermal flux */
            double tot_mass = (magma[i].get_totalC())*mass_spec;
            double T0 = magma[i].getT(), T1 = magma[itrans].getT();
            double dT = magma[i-1].adiabat()*dP;   /* adiabat */
            
            double r_transport = tmass/tot_mass;
            double T0new = T0*(1-r_transport)  + (T1-dT)*r_transport;
            double T1new = (T0+dT)*r_transport + T1*(1-r_transport);
            magma[i].setT(T0new);  magma[itrans].setT(T1new);
            cout << T0 << " -> " << T0new << " , " << T1 << " -> " << T1new << " dT: " << dT << endl;
            
        }else if (r<0 and i!=(isep-1)){
            
            r = abs(r);  anyupward = true;
            if (r>1){ r = 1.; }
            //if (r<1e-4){ continue; }
            itrans = i+1;
            
            tensor1d<double> nm1 = magma[itrans].get_meltC();
            tensor1d<double> ns1 = magma[itrans].get_solidC();
            double solid_mass   = ns1*mass_spec;
            r_compensate = tmass/solid_mass;
            
            if (r_compensate > 1){ r /= r_compensate;  r_compensate = 1.; }
            if (solid_mass == 0) { continue; }

            nm1 += nm*r;    ns  += ns1*r_compensate;
            nm  *= (1-r);   ns1 *= (1-r_compensate);
            
            magma[i].set_meltC(nm);    magma[itrans].set_meltC(nm1);
            magma[i].set_solidC(ns);   magma[itrans].set_solidC(ns1);
            cout << i << "  " << -r << " comp: " << r_compensate << endl;

            /* thermal flux */
            double tot_mass = (magma[i].get_totalC())*mass_spec;
            double T0 = magma[i].getT();
            double T1 = magma[itrans].getT();
            double dT = magma[i].adiabat()*dP;   /* adiabat */
            
            double r_transport = tmass/tot_mass;
            double T0new = T0*(1-r_transport)  + (T1+dT)*r_transport;
            double T1new = (T0-dT)*r_transport + T1*(1-r_transport);
            magma[i].setT(T0new);  magma[itrans].setT(T1new);
            cout << T0 << " -> " << T0new << " , " << T1 << " -> " << T1new << endl;

        }else{
            continue;
        }
    }

    if (anyupward){ homogenize(); }
    /* 2. calculate differential stress 
    double dz = magma[1].getr() - magma[0].getr(), diff = 0;
    for (int i=(isep-1); i>=0; i--){
        cout << i << "  " << diff << "  " << drho[i] << endl;
        diff += drho[i]*g*dz;
        tau_d[i] = 1e17/diff;
    }
    
    3. now compact.
       ... timescale for compaction is given by t = dz/dv,
       where dv = v[i] - v[i+1]. we assume v[-1] = 0 for the bottom boundary
    cout << "-- dz = " << dz << endl;
    for (int i=0; i<isep; i++){
        double dv = v_perc[i];
        if (i!=0 or i!=(isep-1)){ dv -= v_perc[i+1]; }
        
        double tau = dz/dv;
        cout << i << " , tau_c: " << tau/yr2sec << " , tau_d:" << tau_d[i]/yr2sec << endl;
        
        if (abs(tau_d[i]) > abs(tau)){ tau = tau_d[i]; }
    }*/

}
void magma_ocean::homogenize(){
    int m_comp = (int)magma[0].get_meltC().size();
    tensor1d<double>  tot_comp(0.0, m_comp);
    for (int i=isep; i<n; i++){
        tot_comp += magma[i].get_totalC();
    }

    /* separate melt and solid */
    tensor1d<double>  each_comp = tot_comp/(double)(n-isep);
    tensor1d<double>  each_melt(0.0, m_comp);
    for (int j=7; j<10; j++){
        each_melt[j] = each_comp[j];
        each_comp[j] = 0.0;
    }

    /* assign to each grid */
    for (int i=isep; i<n; i++){
        magma[i].set_meltC(each_melt);
        magma[i].set_solidC(each_comp);
    }
    
}
void magma_ocean::grain_settle(){
    /* force grains flowting to settle in the bottom*/
    int m_comp = magma[0].get_meltC().size();
    
    tensor1d<double> tot_melt(0.0,m_comp);
    tensor1d<double> tot_solid(0.0,m_comp);
    for (int i=isep; i<n; i++){
        tot_melt  += magma[i].get_meltC();
        tot_solid += magma[i].get_solidC();
    }
    
    /* calc mass */
    tensor1d<double>     total = tot_melt + tot_solid;
    tensor1d<double> mass_spec = magma[0].get_masvec();
    double m_melt  = tot_melt*mass_spec;
    double m_solid = tot_solid*mass_spec;
    cout << "m_melt: " << m_melt << endl;
    cout << "m_solid:" << m_solid << endl;
    
    /* record density difference, Ra for porous convection */
    ofstream fout("./run3/compare_rho.txt", ios::app);
    if (m_solid == 0){ 
        fout << 0 << "\t" << 0 << "\t" << 0 << "\t" << 0 << endl;
        return;
    }
    
    /* is it really going to settle?
       ... evalute density at the condition of i=isep */
    double Ps = magma[isep].getP(),  Ts = magma[isep].getT();
    tensor1d<double> sol_only(0.0, m_comp-3), liq_only(0.0, 3);
    for (int j=0; j<(int)sol_only.size(); j++){ sol_only[j] = tot_solid[j]; }
    for (int j=0; j<(int)liq_only.size(); j++){ liq_only[j] = tot_melt[j+7];}
    
    gcell  gsol(0.0, Ts, Ps, 0.0, sol_only, "spec_sol_only.txt");
    gcell  gliq(0.0, Ts, Ps, 0.0, liq_only, "spec_liq_only.txt");
    gsol.Gibbsmin_CG();  gliq.Gibbsmin_CG();
    
    double rhos = gsol.getrho(), rhol = gliq.getrho();
    cout << " ---> density, sol: " << rhos << " , liq: " << rhol;
    cout << "\t Mg#: ";
    cout << (sol_only[3]+sol_only[5])/(sol_only[3]+sol_only[4]+sol_only[5]+sol_only[6]);
    cout << " and " << liq_only[0]/(liq_only[0]+liq_only[1]) << endl;
    fout << rhos << "\t" << rhol << "\t";
    fout << (sol_only[3]+sol_only[5])/(sol_only[3]+sol_only[4]+sol_only[5]+sol_only[6]);
    fout << "\t" << liq_only[0]/(liq_only[0]+liq_only[1]) << endl;
    if (rhos < rhol){ return; }
    
    /* incorporate liquid w/ sol:liq ratio = 3:2 
       ... melt fraction of 40% */
    double rrig = 0.409;
    if (isep >= 67){ rrig = 0.403 - (double)(isep-67)*0.005; }
    
    double drag = m_solid*(rrig/(1-rrig));
    if (drag < m_melt && m_solid > 0){
        for (int i=0; i<n; i++){
            cout << "Before settling, in grid " << i << " - ";
            tensor1d<double> inkore = magma[i].get_totalC();
            for (int j=0; j<m_comp; j++){
                cout << inkore[j] << "  ";
            }
            cout << endl;
        }
        
        tensor1d<double> nzero(0.0, m_comp);
        tensor1d<double> melt_fill = tot_melt*(drag/m_melt);
        tensor1d<double> comp_fill = tot_solid + melt_fill;
        double           mass_fill = comp_fill*mass_spec;
        double           mass_rem  = mass_fill;
        
        int iround = 0;
        for (int i=isep; i<n; i++){
            tensor1d<double>  comp_here = magma[i].get_totalC();
            double            mass_here = comp_here*mass_spec;
            
            tensor1d<double>  mel_here = melt_fill*(mass_here/mass_fill);
            tensor1d<double>  sol_here = tot_solid*(mass_here/mass_fill);
            double            mass_nes = (mel_here + sol_here)*mass_spec;
            
            if (mass_nes < mass_rem){
                cout << "org mass at " << i << " : " << mass_here << " new: " << mass_nes << endl;
                magma[i].set_solidC(sol_here);
                magma[i].set_meltC(mel_here);
                
                mass_rem -= mass_nes;
            }else if(mass_rem >0){
                cout << "fill last grid at " << i << " rem: " << mass_rem << " , nes: " << mass_nes << endl;
                
                tensor1d<double> mel_res = melt_fill*(mass_rem/mass_fill);
                tensor1d<double> sol_res = tot_solid*(mass_rem/mass_fill);                
                double m_resid   = (mel_res+sol_res)*mass_spec;

                cout << "mass_here: " << mass_here << " , calced: " << m_resid << " res: " << mass_rem << endl;
                
                double m_liqfill = mass_here - mass_rem;
                tensor1d<double> c_liqfill = tot_melt*(m_liqfill/m_melt);
                magma[i].set_solidC(sol_res);
                magma[i].set_meltC(mel_res + c_liqfill);
                
                tensor1d<double> c_filled = (sol_res+mel_res) + c_liqfill;
                cout << "filled mass : " << c_filled*mass_spec << endl;

                mass_rem = -1.0;
                iround = i-isep;
            }else{
                mel_here = tot_melt*(mass_here/m_melt);
                magma[i].set_solidC(nzero);
                magma[i].set_meltC(mel_here);
            }
        }
        cout << "filling from isep " << isep << " to " << isep+iround << endl;
        
        for (int i=0; i<n; i++){
            cout << "After settling, in grid " << i << " - ";
            tensor1d<double> inkore = magma[i].get_totalC();
            cout << inkore*mass_spec << " : ";
            for (int j=0; j<m_comp; j++){
                cout << inkore[j] << "  ";
            }
            cout << endl;
        }
    }else{
        cout << "no settling, drag: " << drag << " , melt: " << m_melt << endl;
    }
}
void magma_ocean::output(string file_out){
    ofstream fout(file_out, ios::trunc);
    
    cout << "now output. " << endl;
    string dlr = "\t";
    for (int i=0; i<n; i++){
        fout << magma[i].getr() << dlr << magma[i].getP()     << dlr;
        fout << magma[i].getT() << dlr << magma[i].getalpha() << dlr;
        fout << magma[i].melt_fraction() << dlr;
        
        /* calculate Mg# = Mg/(Mg+Fe) */
        Matrix<double>    masst   = magma[i].get_massm().transpose();
        tensor1d<double>  n_solid = magma[i].get_solidC();
        tensor1d<double>  n_melt  = magma[i].get_meltC();
	
        tensor1d<double>  es = masst*n_solid,  em = masst*n_melt;
        fout << es[0]/(es[0]+es[2]+1e-3) << dlr << em[0]/(em[0]+em[2]+1e-3) << dlr;
        
        /* composition */
        for (int j=0; j<(int)n_solid.size(); j++){ fout << n_solid[j]+n_melt[j] << dlr; }
        
        /* desity */
        fout << magma[i].getrho()  << dlr << magma[i].getrhos() << dlr;
        fout << magma[i].getrhol() << dlr << magma[i].getCp()   << dlr;
        if (is_compact == 1){ fout << v_perc[i] << dlr; }
        
        /* recalc melt fraction */
        double v_mel = (n_melt[7]*11.3 + n_melt[8]*12.5 + n_melt[9]*22.67)*1.03;
        tensor1d<double> v_sol(0.0, 3);
        v_sol[0] =(n_solid[0]*2+n_solid[2] +n_solid[3]+n_solid[5]           )*11.3;
        v_sol[1] =(n_solid[1]*2+            n_solid[4]+n_solid[6]           )*12.5;
        v_sol[2] =(n_solid[0]  +n_solid[1] +n_solid[2]+n_solid[3]+n_solid[4])*22.67;
        fout << v_mel/(v_mel+v_sol.sum()) << endl;
        
        double red = v_mel/(v_mel+v_sol.sum());
        if (0 and abs(red-magma[i].melt_fraction())>1e-5){
            cout << "melt: " << endl;
            for (int j=0; j<(int)n_melt.size(); j++){ cout << n_melt[j] << "\t"; }
            cout << endl;
            cout << "solid: " << endl;
            for (int j=0; j<(int)n_melt.size(); j++){ cout << n_solid[j] << "\t"; }
            cout << endl;
            cout << "e-melt: " << endl;
            for (int k=0; k<(int)es.size(); k++){ cout << em[k] << "\t"; }
            cout << endl;
            cout << "e-solid: " << endl;
            for (int k=0; k<(int)es.size(); k++){ cout << es[k] << "\t"; }
            cout << endl;

            double vm =(em[0]*11.3 + em[1]*22.67 + em[2]*12.5)*1.03;
            double vs = es[0]*11.3 + es[1]*22.67 + es[2]*12.5;
            cout << "vol melt: " << vm << " , solid: " << vs << endl;
            cout << "rec melt: " << v_mel << " , solid: " << v_sol.sum() << endl;
            
            cout << "mf: " << magma[i].melt_fraction() << " vs " << red << endl;

            exit(2);
        }
        
        // cout << n_solid[0] << dlr << n_solid[1] << dlr << n_solid[10] << endl;
    }
    
    fout.close();
}


void magma_ocean::solve_explicit(tensor1d<double>& Ao, tensor1d<double>& Bo,
				 tensor1d<double>& Co, tensor1d<double>& S){
    double theta = 1.;
    
    /* explicit side */
    tensor1d<double> Snew(0.0, n);
    for (int i=0; i<n; i++){
        Snew[i] = Co[i]*theta*S[maxv(0,i-1)] + (1+Ao[i]*theta)*S[i] + Bo[i]*theta*S[minv(i+1, n-1)];
    }
    S = Snew;    
}


void magma_ocean::solve_Crank_Nicolson(tensor1d<double>& Ao, tensor1d<double>& Bo,
				       tensor1d<double>& Co, tensor1d<double>& S){
    double theta = 0.5;
    
    /* explicit side */
    tensor1d<double> Snew(0.0, n);
    for (int i=0; i<n; i++){
        Snew[i] = Co[i]*theta*S[maxv(0,i-1)] + (1+Ao[i]*theta)*S[i] + Bo[i]*theta*S[minv(i+1, n-1)];
    }
    S = Snew;
    
    /* convert to implicit-solver matrix */
    tensor1d<double> Ai(0.0, n), Bi(0.0, n), Ci(0.0, n);
    for (int i=0; i<n;     i++){ Ai[i] = 1.0 - Ao[i]*(1-theta); }
    for (int i=0; i<(n-1); i++){ Bi[i] =     - Bo[i]*(1-theta); }
    for (int i=1; i<n;     i++){ Ci[i] =     - Co[i]*(1-theta); }
    
    /* solve tridiag */
    solve_tridiag(Ai, Bi, Ci, S);
}

void magma_ocean::solve_tridiag(tensor1d<double>& Ao, tensor1d<double>& Bo,
				tensor1d<double>& Co, tensor1d<double>& S){
    /* result is stored in S */
    /* but for A, B,C we do not change the original vectors */
    tensor1d<double> A = Ao, B = Bo, C = Co;
    
    int imax = (int)A.size();
    if (imax !=(int)B.size() || imax !=(int)C.size()){
        cout << "diffuse.cpp/solve_tridiag: wrong vector size." << endl;
    }
    
    /* 1st row */
    B[0] /= A[0];    S[0] /= A[0];
    A[0] = 1.0;
    
    for (int j=1; j<imax; j++){
        /* swipe out C[j] to 0.0 */
        A[j] -= B[j-1] * C[j];
        S[j] -= S[j-1] * C[j];
        C[j] = 0.0;
        
        /* divide each component by A */
        B[j] /= A[j];   S[j] /= A[j];
        A[j] = 1.0;
    }
    
    /* solve diag */
    for (int j=(imax-2); j>=0; j--){  /* last row ... A[j-1] Sn[j-1] = Sb[j-1] */
        S[j] -= S[j+1] * B[j];
    }

    // for (int j=0; j<imax; j++){ if (abs(S[j]) < 1e-7){ S[j] = 0; } }
}
