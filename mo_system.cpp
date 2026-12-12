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
magma_ocean::magma_ocean(const int& n0, const double& rmin, const double& rmax, const double& gin,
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

    // for (double P:{4., 4.1, 22.2, 22.8, 23.3}){ cout<< P<<"\t"<< Tpotl_at_Prheo(P*1e9) <<endl;}
    
    n = n0;   isep = 0;  isep_calced = -1;
    g = gin;  D_matrix = 1e-3;
    
    double     dr = (rmax - rmin)/(n-1);
    double     T  = Tpotl;
    string     list_species = obj_init.getlist();
    tensor1d<double> n_init = obj_init.getmole();

    /*
      prepare grid
     */
    double            P  = 0;      /* assume that MO reaches the surface */
    tensor1d<double>  vP(0.0, n);
    M_layer.resize(0.0, n);
    for (int i=(n-1); i>=0; i--){
	vP[i] = P;	
	
	/* calculate density & pressure */
        double rhom = calc_density_BM(P);
        double dP   = rhom*g*dr;
	double ra   = rmin + dr*(i-.5);
	double rb   = rmin + dr*(i+.5);
	M_layer[i] = 4./3*pi*(rb*rb*rb-ra*ra*ra)*rhom;
							  
	/* use finer grid to calculate P */
        int div = 100;
        for (int j=div; j>0; j--){
            rhom = calc_density_BM(P);
            dP = rhom*g*(dr/div);
            P += dP;
        }
    }

    /* set up grid */
    for (int i=0; i<n; i++){
	P = vP[i];
	
        double r    = rmin + dr*i;
        double rhom = calc_density_BM(P);
        double dP   = rhom*g*dr;
        tensor1d<double>  n_here = n_init*(M_layer[i]/M_layer[n-1]);
	
	gcell cell(r, 6000, P, dP, n_here, list_species);
	
        cell.setrho(rhom);
        cell.setrhos(rhom);
        cell.setrhol(rhom);
	
	magma.push_back(cell);
    }
    magma[n-1].setT(Tpotl);
    
    /* for Figure 3 purpose 
    double Tp = 0, Trheo = 0;
    for (int i=0; i<n; i++){
	Tp = Trheo;
        Trheo = calc_Trheo(i, 0.4);
	
	tensor1d<double> tot = magma[i].get_totalC();  int m_comp = tot.size();
	tensor1d<double> sol_only(0.0, m_comp-3), liq_only(0.0, 3);
	for (int j=0; j < (int)sol_only.size(); j++){ sol_only[j] = tot[j]; }
	for (int j=0; j < (int)liq_only.size(); j++){ liq_only[j] = tot[j + m_comp - 3]; }
	    
	gcell gsol(0.0, Trheo, magma[i].getP(), 0.0, sol_only, "spec_sol_only.txt");
	gcell gliq(0.0, Trheo, magma[i].getP(), 0.0, liq_only, "spec_liq_only.txt");
	
	gsol.Gibbsmin_CG_rho();
	gliq.Gibbsmin_CG_rho();
	
	magma[i].setrhos(gsol.getrho());
	magma[i].setrhol(gliq.getrho());

	double dTdrad = magma[i].adiabat() * magma[i].getrho() * g;
	tensor1d<double> nn = magma[i].get_totalC();
	cout << i << "\t" << magma[i].getP()/1e9 << "\t" << Trheo << "\t" << magma[i].melt_fraction();
	cout << "\t" << gsol.getrho() - gliq.getrho() << "\t" << magma[i].getrho();
	cout << "\t" << dTdrad << "\t" << (Tp - Trheo)/dr<< "\t"; //  <<  endl;
	for (int j=0; j<(int)nn.size(); j++){ cout << nn[j] << "\t"; }
	cout << endl;
	} */
    
    
    /* prepare staggered grid */
    r_stag.resize(0.0, n);
    r2_stag.resize(0.0, n);
    for (int i=0; i<n; i++){
	r_stag[i]  = magma[i].getr() + dr*0.5;
	r2_stag[i] = r_stag[i]*r_stag[i];
    }
    
    
    /* for volatiles */
    v_perc.resize(0.0, n);
    c_w.resize(   1.0, n);
    T_Gibbs.resize(0.0, n);
    
    /* 
       initialize atmosphere object 
       (import the results of petitRADTRANS )
    */
    // read_Fconv_Tsurf("./mo_atmos/flux_C2-H10_CHILI.txt");
    read_Fconv_Tsurf("./mo_atmos/flux_C2-H4.txt");
    Tsurf = 2000.;
    kappa_prev = 0.;
    
    /* set initial mushy layer state */
    // set_adiabat(Tpotl);
    set_rigid_boundary(Tpotl);
    
    /* calc initial temperature profile */
    therm_structure(Tpotl);  /* solve for the melt fraction under initial temperature profile */
    
    cout << "object magma_ocean, constrcuted (mo_system.cpp) " << endl;
}
double magma_ocean::calc_density_BM(double P){
    double K0d = 4., K = 120e9;
    return 3600 * pow(1.0 + K0d*P/K, 1./K0d);
}
double magma_ocean::find_rigid_boundary(){
    /* find the depth below which the layer becomes rheologicaly rigid.
       first, record the previous isep */
    int isep_prev = isep;
    
    double rrigid = magma[0].getr();
    for (int i=(n-2); i>=0; i--){
        if (magma[i].melt_fraction() < mfcrit){
            cout << "rigid boundary: " << i << " - " << magma[i].getr()/1e3 << " km from center" << endl;
	    cout << "mf[isep] = " << fixed << magma[i].melt_fraction() << "\t [isep+1] = " << magma[i+1].melt_fraction() << endl;
            rrigid = magma[i].getr();
            isep = i;   // the topmost grid which is deeper than the rheological transition
            break;
        }
    }

    /* if isep changed, reset Trheo_above and Tfront_above */
    if (isep != isep_prev){
	cout << "isep changed to: " << isep << "\t <-" << isep_prev << endl;
	// isep = isep_prev;
    }
    
    /* find the depth below which the layer becomes basal magma ocean */
    ibmo = 0;
    double mfbmo = .4;
    if (magma[0].melt_fraction() < mfbmo and isep > 0){
	return rrigid;
    }else{
	for (int i=0; i<isep; i++){
	    if (magma[i].melt_fraction() < mfbmo){
		cout << "basal magma ocean: ibmo = " << i << endl;
		ibmo = i;
		break;
	    }
	}
    }

    return rrigid;
}
void magma_ocean::therm_structure(double Tpotl){
    /* 
       solve for melt fraction within the mushy layer
       using Gibbs energy minimization


       ... ONLY if! any cell changed by more than 0.1 K
    */
    magma[n-1].setT(Tpotl);

    /* check if T has changed significantly since last time */
    bool run_Gibbs = false;
    int  imax = minv(isep+1, n-1);
    for (int i=imax; i>=0; i--){
	if (fabs(magma[i].getT() - T_Gibbs[i]) > 0.1){ run_Gibbs = true; break; }
    }
    
    if (run_Gibbs){
#pragma omp parallel for
	for (int i=imax; i>=0; i--){
	    magma[i].set_Tsolidus();
	    magma[i].Gibbsmin_CG();
	    T_Gibbs[i] = magma[i].getT();
	    
	    if (i%10 == 0 or i>isep-5){
#pragma omp critical
		cout << "At height " << i << " -- T = " << setw(7) << fixed << magma[i].getT() << "\t phi = " << magma[i].melt_fraction() <<endl;
	    }
	}
    }
    
    /* rigid magma ocean region does NOT follow adiabat gradient... */
    find_rigid_boundary();
    homogenize();
}
double magma_ocean::heat_capacity(double rbot, double rtop){
    /* calculate heat capacity between rbot and rtop */
    /* find the corresponding grid no. */
    int ibot = 0, itop = 0;
    for (int i=0; i<n; i++){ if (magma[i].getr() >= rbot){ ibot = i; break;} }
    for (int i=0; i<n; i++){ if (magma[i].getr() >= rtop){ itop = i; break;} }
    
    double Mm = 0, Cm = 0;
    for (int i=ibot; i<itop; i++){
        double ra  = magma[i].getr();
        double rb  = magma[i+1].getr();
        double rho = magma[i].getrho();
        double dM  = rho*(4./3*M_PI*(rb*rb*rb-ra*ra*ra));
        double dCp = dM*CpSi;
	if (magma[i].melt_fraction() > 0 and magma[i].melt_fraction() < 1){
	    /* partially molten region has a higher heat capacity */
	    dCp = dM*(CpSi + dH*magma[i].getdphidT());
	}
        
        Mm += dM;  Cm += dCp;
    }
    cout << "Mass of magma: " << Mm << "\t ibot, isep: " << ibot << "\t" << isep << "\t" << rbot << "\t" << rtop << endl;
    return Cm;
}
void magma_ocean::next(double dt){
    /* existence of rheologicaly rigid layer */
    double rrigi = magma[isep].getr();
    double rsurf = magma[n-1].getr();
    double rcore = magma[0].getr();
    
    double Lm = rsurf - rrigi;     /* depth of soft  magma ocean */

    // for core heat flux
    // double Lr = rd - rcore;     /* depth of rigid magma ocean */
    // double Tbase = magma[0].getT();
        
    /* potential temperature */
    double Tpotl   = magma[n-1].getT();
    double Cpmagma = heat_capacity(rrigi, rsurf);
    cout << "Tsurf: "<< Tsurf << " , Tpotl: " << Tpotl << " , isep: " << isep << endl;
    
    if (Tpotl > 10000) { exit(2); } // emergency stop

    
    /* 0. Rayleigh number of magma ocean & surface heat flux */
    double Fsurf;
    cout << "calc Tsurf will " << Tpotl << " K. \t" << Lm/1e3 << " km. " << endl;
    tie(Tsurf, Fsurf) = calc_Tsurf(Tpotl, Lm);
    Fsurf *= 4*pi*(rsurf*rsurf);
    
    
    /* thermal evolution of mushy layer 
       1. set the boundary between liquid-mushy layers */
    set_rigid_boundary(Tpotl);
    // set_adiabat(Tpotl);

    
    /* 2-1. calculate percolation velocity, 
       used in `solid_convection` (i.e. advection-diffusion equation) */
    percolation_velocity(D_matrix);
    tensor1d<double> cold = c_w;   // save c_w to calculate effective percolation velocity

    /* 2-2. solve for instability 
       ... in this function, thermal evolution of magma ocean (liquid layer) is also solved */
    double Frb = solid_convection(dt, Fsurf, Cpmagma);
    cout << "solid convection done." << endl;
    
    /* 3. solve for compositional evolution  */
    compact(dt, cold);
    
    /* thermal evolution of liquid layer  */
    double delT = (Fsurf - Frb)*dt/Cpmagma, Tbot = magma[isep+1].getT();
    cout << "check Tpotl: " << magma[n-1].getT() << "\t" << Tpotl - delT << endl;
    Tpotl -= delT;
    if (std::isnan(Tpotl)){ exit(2); }
    
    cout << "Tpotl =  "<<Tpotl<<" K. Lm = "<< Lm <<  "\t Tsurf: "<< Tsurf << "\t" << endl;
    cout << "delT: " << delT << "\t Cpmagma: " << scientific << Cpmagma << "\t Fsurf: " << Fsurf << " v.s. " << Frb << endl;

    record_totalC(4.);
    therm_structure(Tpotl);             /* solve for temperature grad of soft magma ocean
					   assmuing adiabat */
    record_totalC(5.);
    
    cout << "adiabat[isep=" << isep << "]: " << magma[isep].adiabat() << " K/Pa"
         << "  (alpha=" << magma[isep].getalpha() << " Cp=" << magma[isep].getCp()
         << " rho=" << magma[isep].getrho() << " T=" << magma[isep].getT() << ")" << endl;
    cout << "end step" << endl;
    
}
double magma_ocean::quadratic_root(double a, double b, double c){
    double disc = b*b - 4*a*c;
    if (disc < 0.0){ disc = 0.0; }
    
    return (-b + sqrt(disc))/(2*a);
}
double magma_ocean::Tpotl_at_Prheo(double P){
    /* Invert Prheo(Tpotl) to get the mantle potential temperature at which the rheological front is at pressure P.
       Mirrors the forward relation used to compute Prheo. */

    /* Branch 1: Tpotl < 1445 */
    if (P < 4.1e9){
	const double a = 2.1697e4, b = -4.1697e7, c = 1.8959420475e10;
	double T = quadratic_root(a, b, c-P);
	if (T < 1445.0){ return T; }
    }
    
    /* Branch 2: 1445 <= Tpotl < 1645 */	
    if (P < 10.6e9){
	const double a = 7.466e4, b = -1.9776e8, c = 1.338823874e11;
	double T = quadratic_root(a, b, c-P);
	if (T >= 1445.0 && T < 1645.0){ return T; }
    }

    /* Branch 3: 1645 <= Tpotl < 1800 */
    if (P < 14.7e9){
        const double a = 80316.0, b = -2.5105e8, c = 2.0623916e11;
        double T = quadratic_root(a, b, c-P);
        if (T >= 1645.0 && T < 1800.0){ return T; }
    }
    
    /* Branch 4: Tpotl >= 1800 */
    double T_lin = (P/1e9 + 53.827) / 0.038;
    if (T_lin >= 1800.0 && T_lin < 2330.0){
	double P_lin  = (0.038*T_lin - 53.827)*1e9;
	double P_quad = 244500.0*(T_lin*T_lin) - 1.1087e9*T_lin + 1.28997e12;
	if (P_lin < P_quad){ return T_lin; }
    }
    
    /* Branch 5: High T region */
    const double a = 244500.0, b = -1.1087e9, c = 1.28997e12;
    return quadratic_root(a, b, c-P);


}

void magma_ocean::set_rigid_boundary(double Tpotl){
    /* calc the rheological transition pressure from the MO potential T (Tpotl)
       ... the liquid part of MO has an adiabat, 
       .   and assuming a composition, P_thro can be predicted */
    
    double Prheo = 244500*(Tpotl*Tpotl) - 1.1087e9*Tpotl + 1.28997e12;
    if       (Tpotl < 1445){ Prheo = 21697*(Tpotl*Tpotl) - 4.1697e7*Tpotl + 1.8959420475e10; }
    else if  (Tpotl < 1645){ Prheo = 74660*(Tpotl*Tpotl) - 1.9776e8*Tpotl + 1.338823874e11;  }
    else if  (Tpotl < 1800){ Prheo = 80316*(Tpotl*Tpotl) - 2.5105e8*Tpotl + 2.0623916e11;    }
    else if  (Tpotl < 2330){
	double Prheo_low = (0.038*Tpotl - 53.827)*1e9;
	// double Prheo_low = (0.0634*Tpotl - 113.62)*1e9;
	if (Prheo_low < Prheo){ Prheo = Prheo_low; }
    }
    
    /* Prheo from the previous step */
    double Prheo_now = magma[isep].getP();
    cout << "MO solidifies below " << Prheo/1e9 << " GPa. Now " << Prheo_now/1e9 << endl;
    cout << "isep = " << isep << "\t" << magma[isep].melt_fraction() << endl;
    cout << "s +1 = " << isep+1 << "\t" << magma[isep+1].melt_fraction() << "\t";
    cout << magma[isep+1].getT() << endl;
    
    if (Prheo_now < Prheo){
	cout << "mo_system.cpp, set_rigid_boundary: no change in isep." << endl;
    }else{
	/* The loop below set T for i > isep, 
	   but at the beginning of solidification, i = 0 has to be calculated as well. 
	   Thus, isep is manually set to -1 so that the loop calcs i = 0 */
	if (isep == 0){ isep = -1; }
	
	/* set the T and equilibrium composition of the solidified region 
	   so that phi = 0.4 */
	bool calculated = false;
	for (int i=isep+1; i<n; i++){
	    double Phere = magma[i].getP(), There = magma[i].getT();
	    magma[i].set_Tsolidus();
	    
	    /* if i=i is deeper than the rheological front... */
	    if (Phere > Prheo){
		double Tnew;
		if (calculated) { Tnew = Trheo_above; }
		else{             Tnew = calc_Trheo(i, mfcrit); }
		cout << "Trheo [" << i << "] at " << magma[i].getP()/1e9 << " GPa: " << Tnew << "\t" << calculated << endl;
		
		// save rheological transition temperature for i+1 grid
		magma[i+1].set_Tsolidus();
		Trheo_above = calc_Trheo(i+1, mfcrit);
		calculated = true;
		
		// set the tempeature in the cell above as well for solid_convection calculation
		isep_calced = i;
		
		double Gamma = magma[i].adiabat();
		Tfront_above = Tnew - Gamma*magma[i].getdP();
		if (Tfront_above < Trheo_above){ Tfront_above = Trheo_above; }
		magma[i+1].setT(Tfront_above);
		
		if (Tnew < There){
		    magma[i].setT(Tnew);		    
		    cout << "setting T[" << i+1 << "]: ";
		}
		else{
		    magma[i].setT(There);
		    cout << "no change in i, setting T[" << i+1 << "]: ";
		}
		cout << Tfront_above << "\t , Trheo [" << i+1 << "]: " << Trheo_above << endl;
		
		magma[i].Gibbsmin_CG();
		
		cout << "solidified at " << i << "\t" << Phere/1e9 << " GPa \t" << Tnew << " K , Torg: " << There << " K ,  phi = " << magma[i].melt_fraction();
		cout << "\t" << magma[i+1].getT() << endl;
		// cout << i << "\t" << Phere/1e9 << "\t" << Tnew << "\t" << magma[i].melt_fraction() << "\t" << magma[i].adiabat() << endl;
		
	    }else{
		// isep is one before (= the topmost grid where it's below the rheological transition)
		isep = i-1;

		// if isep has changed, `Tfront_above` and `Trheo_above` have to be updated as well
		if (isep != isep_calced){
		    isep_calced = isep;
		    Trheo_above = calc_Trheo(isep+1, mfcrit);

		    double Trheo_here  = calc_Trheo(isep, mfcrit);
		    Tfront_above = Trheo_here - magma[isep].adiabat() * magma[isep].getdP();
		    if (Tfront_above < Trheo_above){ Tfront_above = Trheo_above; }
		    magma[i+1].setT(Tfront_above);
		}
		
		
		cout << "set isep is at " << isep << "\t" << magma[isep].getP()/1e9 << " GPa \t" << magma[isep].getT() << " K , phi = " << magma[isep].melt_fraction() << endl;
		break;
	    }
	}
    }
    cout << "fin: set_rigid_boundary at " << isep << "\t" << magma[isep].getT() << "\t" << magma[isep+1].getT() << endl;
}
double magma_ocean::calc_Trheo(int i, double mf_target){
    double PGPa = magma[i].getP()/1e9;
    double Tsol =  -0.1833*PGPa*PGPa + 50.286*PGPa + 1696.1; // 11.1 * PGPa + 3679.3;
    
    return calc_Trheo(i, mf_target, Tsol-400, Tsol+650);
}
double magma_ocean::calc_Trheo(int i, double mf_target, double T0, double T1){
    
    magma[i].setT(T0);
    magma[i].Gibbsmin_CG(1);
    double mf0 = magma[i].melt_fraction();
    
    magma[i].setT(T1);
    magma[i].Gibbsmin_CG(1);
    double mf1 = magma[i].melt_fraction();

    bool density_calced = false;
    while (T1 - T0 > 0.001){
	double TA = (T0 + T1)*.5;
	
	magma[i].setT(TA);
	magma[i].Gibbsmin_CG(1);
	
	double mfA = magma[i].melt_fraction();

	if ((mfA > mf_target-0.05 and mfA < mf_target+0.05 and !density_calced)){
	    density_calced = true;
	    
	    /* Compute rhos/rhol from the converged composition so that
	       melt_fraction() remains consistent after calc_Trheo returns */
	    tensor1d<double> tot = magma[i].get_totalC();  int m_comp = tot.size();
	    tensor1d<double> sol_only(0.0, m_comp-3), liq_only(0.0, 3);
	    for (int j=0; j < (int)sol_only.size(); j++){ sol_only[j] = tot[j]; }
	    for (int j=0; j < (int)liq_only.size(); j++){ liq_only[j] = tot[j + m_comp - 3]; }
	    
	    gcell gsol(0.0, TA, magma[i].getP(), 0.0, sol_only, "spec_sol_only.txt");
	    gcell gliq(0.0, TA, magma[i].getP(), 0.0, liq_only, "spec_liq_only.txt");
	    // cout << sol_only.size() << "\t" << liq_only.size() << "\t" << TA << "\t";
	    // for (int j=0; j<(int)tot.size(); j++){ cout << tot[j] << "\t"; } cout << endl;

	    gsol.Gibbsmin_CG_rho();
	    gliq.Gibbsmin_CG_rho();
	    
	    magma[i].setrhos(gsol.getrho());
	    magma[i].setrhol(gliq.getrho());
	}
	
	if (mfA > mf_target){ T1 = TA;  mf1 = mfA; }
	else                { T0 = TA;  mf0 = mfA; }
	
	// cout << "calc_Trheo: " << fixed << T0 << "\t" << T1 << "\t Tsol: " << magma[i].getTsol() << "\t" << mf0 << "\t" << mf1 << "\t" << magma[i].getP()/1e9 << "\t" << magma[i].getrhos() << "\t" << magma[i].getrhol() << endl;
	
    }

    if (abs(mf1 - mf0) > 0.005){ T1 = calc_Trheo(i, mf_target, T0-50, T1+50); }
    // cout << "calc_Trheo: " << fixed << T0 << "\t" << T1 << "\t Tsol: " << magma[i].getTsol() << "\t" << mf0 << "\t" << mf1 << "\t" << magma[i].getP()/1e9 << "\t" << magma[i].getrhos() << "\t" << magma[i].getrhol() << endl;
    
    magma[i].setT(T1);
    magma[i].Gibbsmin_CG();
    
    return T1;
}

/* 
   solid_convection:
   
   solve for the cooling by Rayleigh-Taylor instability within the rheologically solid layer
   return heat flux from the top of the rheo-solid layer, emitted to the rheo-liquid layer
*/
double magma_ocean::solid_convection(double dt, double Qsurf, double Cpmagma){
    double dr    = magma[1].getr() - magma[0].getr();
    double rbase = magma[0].getr() - dr;
    double kappah_max = 3000;
    
    double div = dt/(dr*dr) * kappah_max*4;
    cout << "div by " << div << "\t kappa max = " << kappa_prev << endl;

    /* magma ocean potential temperature */
    double Tpotl = magma[n-1].getT();
    
    /* check water mass balance */
    double tot_w_bef = 0.0, totMup = c_w[isep+1] * M_layer[isep+1];
    for (int i=0; i<=n-1; i++){ tot_w_bef += c_w[i] * M_layer[i]; }
    cout << "cw = " << c_w[isep+1] << " @" << isep+1 << "\t" << c_w[isep] << endl;
    
    /* Estimate viscosity */
    tensor1d<double> mu(0., n), T(0., n);
    tensor1d<double> dTdr(0.0, n), dTdr_ad(0.0, n), superad(0.0, n), superdrho(0.0, n);
#pragma omp parallel for
    for (int i=(isep+1); i>=0; i--){
	double mf  = magma[i].melt_fraction();
	double P   = magma[i].getP();
	double Th  = magma[i].getT();
	double rho = magma[i].getrho();

	double Tref = 1600 + P/1e9 * 1300 / 135;
	double Eact = 300e3;
	
	if (mf > mfcrit){ mf = mfcrit; }
	if (magma[i].getP() < 24e9){ mu[i] = 1e19 * exp(-26 * mf + Eact/R*(1/Th - 1/Tref)); }
	else                       { mu[i] = 1e21 * exp(-26 * mf + Eact/R*(1/Th - 1/Tref)); }
	
	// cout << i << "\t" << mu[i] << endl;
	
	/* Store temperature and adiabat as well */
	T[i]       = magma[i].getT();
	dTdr_ad[i] = magma[i].adiabat()*(rho*g); // 0.5*(magma[i].adiabat()+magma[i+1].adiabat())*(rho*g); //
	
	/* Calculate drho/dr to account for the compositional effect */
	gcell  ad(0.0, magma[i].getT() - dTdr_ad[i]*dr, magma[i+1].getP(), 0.0, magma[i].get_totalC(), magma[i].get_list());
	cout << "*" << flush;
	ad.set_Tsolidus();  ad.setrhos(magma[i+1].getrhos());  ad.setrhol(magma[i+1].getrhol());
	ad.Gibbsmin_CG();
	double rho_up = magma[i+1].getrho(), rho_ad = ad.getrho();
        superdrho[i]  = (rho_up - rho_ad)/dr;
    }
    
    /* 
       save the curent present thermal stucture 
       to calculate the total thermal energy within the mushy layer
       BEFORE the Rayleigh-Taylor instability
    */
    tensor1d<double> Told = T, cold = c_w;
    
    /* prepare temperture arrays */
    tensor1d<double> kappah(0.0, n), kappah_real(0.0, n);
    double Frb = 0., dFrb = 0., J_w = 0.;
    
    /*
      A. derive kappah (effective thermal diffusivity)
      from superad (= thermal gradient dT/dz - adiabatic gradient)

      &

      B. solve for thermal evolution

      to assure numerical stability, timestep is divided by `div`
     */
    auto t_loop_start = std::chrono::steady_clock::now();
    int    idiv  = (int)(div+1);
    double dtdiv = dt/idiv;
    tensor1d<double> RHS(0.0, n), RHS_c(0.0, n), Tnew(0.0, n);
    for (int j=0; j<idiv; j++){
	/* prepare dJw, leak of water from the top of mushy layer (i=isep) */
	double dJw = 0.;
	
	/* A. calc temperature gradient */
	for (int i=isep; i>=0; i--){
	    dTdr[i] = (T[i]-T[i+1])/dr;

	    /* 
	       calc superadiabaticity 
	       - subadiabatic dTdr may appear, 
	       - which can be a source of numerical instabiltiy 
	       
	       but BMO is Fe-rich and cannot participate in instability
	    */
	    superad[i] = dTdr[i] - dTdr_ad[i];
	    if (superad[i] < 0 or i < ibmo ) superad[i] = 0.;

	}
	if (j==0){
	    cout << "isep: " << superad[isep] << "\t" << T[isep] - T[isep+1] << "\t" << magma[isep].adiabat()*magma[isep].getdP() << endl;
	}
	
	/* Estimate effective thermal diffusivity */       
	for (int i=isep; i>=0; i--){
	    /* Determine mixing length */
	    double Lbot = magma[i].getr()   - rbase;
	    double Ltop = magma[n-1].getr() - magma[i].getr();

	    if (ibmo > 0){
		if     (i>=ibmo){ Lbot = magma[i].getr()   - magma[ibmo].getr(); }
		else if(i <ibmo){ Ltop = magma[ibmo].getr()- magma[i].getr();    }
	    }

	    
	    /* Set mixing length as the distance to the nearest boundary layer */
	    double Lrheo = Lbot;
	    if (Ltop < Lrheo) Lrheo = Ltop;
	    if (Lrheo == 0){  Lrheo = dr*.5; }  // For the lowermost grid
	    Lrheo *= 2.5;                       // Wagner et al. 2019
	    
	    
	    /* Calculate effective Eddy diffusivity 
	       ... kappah = g/(18*mu) * L^4 * (drho/dz - drho/dz|s)
	       
	       Under a uniform composition:
	       ... kappah = g/(18*mu) * (alpha * rho * L^4) * (dT/dz - dT/dz|s)
	       
	       Ideally, we would use d(rho)/dz - (d(rho)/dz)|s in all cases, 
	       but computing (d(rho)/dz)|s can be numerically sensitive to errors from
	       Gibbs energy minimization, so we only use it when the composition is non-uniform.
	     */
	    double rho      = magma[i].getrho();
	    double ddrhodrT = magma[i].getalpha() * rho * superad[i];   double normalize = 10.;
	    if     (superdrho[i] < 0 and superdrho[i]*(-0.8) > ddrhodrT and i < 20){
		ddrhodrT = 0.;
		if (j==0){ cout << i << " P " << superdrho[i] << "\t" << ddrhodrT << "\t" << dTdr[i] - dTdr_ad[i] << endl;}
	    }
	    else if(superdrho[i] > 0 and (superad[i]==0 or superdrho[i] > ddrhodrT*normalize) and i < isep){
		if (j==0){ cout << i << " A " << scientific << superdrho[i] << "\t" << ddrhodrT << endl;}
		ddrhodrT = superdrho[i]/normalize;
	    }

	    if ((i < 7 or i > 190) and j==0){
		cout << i << " Q " << superdrho[i] << "\t" << ddrhodrT << "\t" << dTdr[i] - dTdr_ad[i] << endl;
	    }
	    
	    kappah[i] = ddrhodrT * g*(Lrheo*Lrheo*Lrheo*Lrheo) / (18*mu[i]);
	    kappah_real[i] = kappah[i];
	    
	    // cout << i << "\t" << kappah[i] << "\t" << superdrho[i] << "\t" << 2e-5 * rho * superad[i] << "\t" <<  rho*rho/magma[i].getKs()*g << endl;
	    
	    
	    /* cap kappah to avid numerical instability */
	    if (kappah[i] > kappah_max) kappah[i] = kappah_max;
	}

	/* save for the next timestep */
	if (j==0){ kappa_prev = kappah.max(); }

	/* B. solve for thermal evolution:
	   4*pi*r2*dr * rho*Cp * dT/dt = -4*pi*r2 * Fup + 4*pi*r2 * Fdown
	   
	   -->
	   
	   eliminate 4*pi from both sides:
	   r2*dr * rho*Cp * dT/dt = -r2*Fup + r2*Fdown
	   <-- This corresponds to RHS[i]
	   
	   F = kappah * rho * CpSi * (dT/dz)
	   
	   eliminate rho from both sides:
	   r2*dr * Cp * dT/dt = -r2*kappah*CpSi*(dT/dz)_up + r2*kappah*CpSi*(dT/dz)_down
	   <-- This corresponds to RHS[0]
	*/	
	for (int i=isep; i>=1; i--){
	    double Cp   = CpSi + dH*magma[i].getdphidT();
	    double rhup = magma[i].getrho(), rhdn = magma[i-1].getrho(), rhab = magma[i+1].getrho();
	    double V    = (cube(r_stag[i]) - cube(r_stag[i-1]))/3.;
	    
	    /* dT/dt */
	    RHS[i] = - (r2_stag[i]) * kappah[i]   * rhup * CpSi * superad[i]
		+ (r2_stag[i-1])  * kappah[i-1] * rhdn * CpSi * superad[i-1];
	    // dFrb += RHS[i];  // to check energy conservation
	    RHS[i] *= (dtdiv/ (V*rhup*Cp) );

	    /* dcw/dt - water evolution (advection-diffusion eq.) */
	    RHS_c[i] = + (r2_stag[i]) * kappah[i]   * rhup * (c_w[i+1] - c_w[i])/dr  // kappah = 0
		-    (r2_stag[i-1]) * kappah[i-1] * rhdn * (c_w[i] - c_w[i-1])/dr  ; // kappah = 0
	    
	    if (v_perc[i] > 0){     RHS_c[i] -= (r2_stag[i])     * v_perc[i] * rhup*c_w[i]; }
	    else if (v_perc[i] < 0){RHS_c[i] += (r2_stag[i-1]) * v_perc[i] * rhup*c_w[i]; }
	    
	    if (v_perc[i-1]>0){     RHS_c[i] += (r2_stag[i-1]) * v_perc[i-1] * rhdn*c_w[i-1]; }
	    if (v_perc[i+1]<0){     RHS_c[i] -= (r2_stag[i])   * v_perc[i+1] * rhab*c_w[i+1]; }
	    dJw += RHS_c[i];

	    RHS_c[i] *= (dtdiv/ (M_layer[i]/4/pi) );
	    
	    /* check code to: is 4/3*pi*(rup3 - rdown3) = 4*pi*r*r*dr valid? --> Yes! */
	    // if (j==0){ cout << " V " << i << "\t" << V << "\t d2dr " << r*r*dr << endl; }
	}
	
	double Cp0 = CpSi + dH*magma[0].getdphidT();
	RHS[0]  = -(r2_stag[0]) * kappah[0] * CpSi * superad[0];
	// dFrb += RHS[0]*magma[0].getrho(); // to check energy conservation
	RHS[0] *= (dtdiv/(dr * rbase*rbase * Cp0 ));
	
	RHS_c[0]  = +(r2_stag[0]) * kappah[0] * magma[0].getrho() * (c_w[1] - c_w[0])/dr ; // kappah = 0
	if (v_perc[0]>0){ RHS_c[0] -= (r2_stag[0]) * v_perc[0] * magma[0].getrho()*c_w[0]; }	
	if (v_perc[1]<0){ RHS_c[0] -= (r2_stag[0]) * v_perc[1] * magma[1].getrho()*c_w[1]; }
	dJw += RHS_c[0];
	RHS_c[0] *= (dtdiv/(M_layer[0]/4/pi));

	
	/* update T and water content */
	double cw_iplus1 = c_w[isep+1];
	for (int i=0; i<n; i++){
	    Tnew[i] = T[i]+RHS[i];
	    c_w[i] += RHS_c[i];
	}
	
	/* heat & water flux to the magma ocean layer */
	double Qrb = (4*pi*r2_stag[isep]) * kappah[isep] * magma[isep].getrho() * CpSi * superad[isep];
	Frb += Qrb/ idiv;
	
	J_w += dJw * (4*pi) / idiv;
	c_w[isep+1] = cw_iplus1 - (dJw*4*pi*dtdiv) / M_layer[isep+1];
	
	/* update magma ocean potential temperature according to Qrb
	 ... */
	Tpotl -= (Qsurf - Qrb) * dtdiv / Cpmagma;
	
	double Tpotl_isep_sol   = Tpotl_at_Prheo(magma[isep].getP());
	double Tpotl_iplus1_sol = Tpotl_at_Prheo(magma[isep+1].getP());	
	double cooling_fraction = 1. - (Tpotl - Tpotl_iplus1_sol) / (Tpotl_isep_sol - Tpotl_iplus1_sol);
	
	/*
	if (cooling_fraction < 0){ cooling_fraction = 0.;
	    if (j==(idiv-1)){cout << "neg cool:" << Tpotl <<"\t"<<Tpotl_isep_sol<<"\t"<<Tpotl_iplus1_sol << endl;}
	    }*/
	
	// if (j%100 == 0){ cout << T[isep+1] << "\t" << Tpotl - (Qsurf - Qrb) * dtdiv / Cpmagma << "\t" << Qrb << "\t" << cooling_fraction << "\t" << Tfront_above << "\t" << Trheo_above << "\t" << Tfront_above + (Trheo_above - Tfront_above) * cooling_fraction << endl; }
	
	// cooling_fraction = maxv(0.0, cooling_fraction);
	Tnew[isep+1] = Tfront_above + (Trheo_above - Tfront_above) * cooling_fraction;


	if (j==(idiv-1) or j==0){
	    cout << 0 << " -- " << kappah[0] <<  "\t" << RHS[0] << "\t" << T[0] << "\t -> \t" << Tnew[0] << "\t" << mu[0] << "\t" << dTdr_ad[0]*dr << "\t" << dTdr[0]*dr << "\t" << magma[0].getCp() << endl;

	    int imin = 0; // maxv(0, isep-20);
	    for (int i=imin; i<=isep; i++){
		if (std::isnan(Tnew[i])) exit(2);
		cout << i << "\t" << fixed << setprecision(8) << kappah[i] <<  "\t" << superad[i] << "\t" << superdrho[i] << "\t" << RHS[i]*idiv << "\t" << setprecision(6) << Told[i] << "\t - > \t" << Tnew[i] << "\t";
		cout << scientific << mu[i] << "\t" << (dTdr[i] - dTdr_ad[i])*dr << "\t" << fixed << dTdr_ad[i]*dr << "\t" << magma[i].melt_fraction() << endl;
	    }
	    cout << isep+1 << " -- upper " <<  "\t" << fixed << "\t" << Told[isep+1] << "\t -> \t" << Tnew[isep+1] << "\t mf = " << magma[isep+1].melt_fraction() << "\t c = " << cooling_fraction << endl;
	    cout << "Tpotl: " << Tpotl_isep_sol << "\t -> " << Tpotl_iplus1_sol << "\t Tpotl now = " << Tpotl << endl << endl;
	}

	/* update temperature & water concentration */
	T   = Tnew;
	
    }
    auto t_loop_end = std::chrono::steady_clock::now();
    double loop_ms = std::chrono::duration<double, std::milli>(t_loop_end - t_loop_start).count();
    cout << "loop time: " << loop_ms << " ms  (" << idiv << " sub-steps, "
	 << loop_ms/idiv << " ms/step)\n";
    cout << "cw = " << c_w[isep+1] << " @" << isep+1 << "\t" << c_w[isep] << endl;

    cout << "T[isep+1] bound: " << Tfront_above << "\t -> " << Trheo_above << endl;
    
    /*
       calculate the total thermal energy within the mushy layer
       BEFORE and AFTER the Rayleigh-Taylor instability
    */
    double Ebef = 0., Eaft = 0., Cpm = 0.;
    for (int i=isep; i>=0; i--){
        double ra  = magma[i].getr();
	double rho = magma[i].getrho();
	double V   = 0.;
	if (i>0){
	    V = (cube(r_stag[i]) - cube(r_stag[i-1]))/3.;
	}
        double dCp = (rho*4.*M_PI*V) * (CpSi + dH*magma[i].getdphidT());
	if (i==0){ dCp = (rho*4.*M_PI*rbase*rbase*dr) * (CpSi + dH*magma[i].getdphidT()); }
	
	Cpm  += dCp;
	Ebef += dCp * Told[i];
	Eaft += dCp * T[i];
	
	// if (i==isep){ cout << "Cp[isep] = " << dCp << "\t" << rho * V << endl;}
    }
    
    // check that Frb and d(thermal energy) are the same
    cout << "heat loss from mush: " << scientific << (Ebef - Eaft)/dt << "\t" << Frb << "\t";
    cout << Cpmagma*(Tpotl-magma[n-1].getT()) / dt + Qsurf  << "\t Cp = " << Cpm << "\t" << isep << endl;
    Frb = (Ebef - Eaft)/dt;
    
    /* 
       heat flux leaving the rheologically-solid layer
       when calculated very crudely
       double rhoi = magma[isep].getrho();
       double Frb_crude  = (4*pi*r_stag[isep]*r_stag[isep]) * kappah[isep] * rhoi * CpSi * superad[isep];
       cout << "\t" << Frb << "\t crude: " << Frb_crude << endl;
     */
    
    // store results
    cout << fixed;
    cout << "kappah max " << kappah_real.max() << "\t should div by" << dt/(dr*dr/kappah_real.max())<< "\t" << endl;
    for (int i=0; i<=(isep+1); i++){ magma[i].setT(T[i]); }
    magma[n-1].setT(Tpotl);
    

    double tot_w_aft = 0.0;
    for (int i=0; i<=n-1; i++){ tot_w_aft += c_w[i] * M_layer[i]; }
    cout << scientific;
    cout << "water change: " << tot_w_bef << "\t -> " << tot_w_aft << " dM = " << J_w*dt << "\t" << tot_w_aft - tot_w_bef << "\t"  << endl;
    cout << "isep+1 " << totMup << " -> " <<  c_w[isep+1] * M_layer[isep+1] << "\t" << c_w[isep+1] * M_layer[isep+1] - totMup <<endl;
    
    return Frb;
}

/* calc drho & vperc
   -- density difference & Darcy flux */
tensor1d<double> magma_ocean::percolation_velocity(double D){
    int                 m_comp = magma[0].get_meltC().size();
    tensor1d<double> mass_spec = magma[0].get_masvec();
    
    double dr= magma[1].getr() - magma[0].getr();

    /* reset v_perc */
    v_perc = 0.;

    int imax = minv(isep+1, n-1);
    for (int i=0; i<=imax; i++){
	double phih = magma[i].melt_fraction();
	if (phih==0 or phih == 1.){ v_perc[i] = 0; continue; }
	
	/* calculate solid and melt density */
	double           Ph = magma[i].getP(),  Th = magma[i].getT();
	tensor1d<double> tot= magma[i].get_totalC();
	
	/* separate solid and melt components */
	tensor1d<double> sol_only(0.0, m_comp-3), liq_only(0.0, 3);
	for (int j=0; j<(int)sol_only.size(); j++){ sol_only[j] = tot[j]; }
	for (int j=0; j<(int)liq_only.size(); j++){ liq_only[j] = tot[j+m_comp-3];}
	
	/* equilibrium composition (Gibbs free energy minimization) */
	string file_sol = "spec_sol_only.txt";
	string file_liq = "spec_liq_only.txt";
	
	gcell  gsol(0.0, Th, Ph, 0.0, sol_only, file_sol);
	gcell  gliq(0.0, Th, Ph, 0.0, liq_only, file_liq);
	gsol.Gibbsmin_CG_rho();
	gliq.Gibbsmin_CG_rho();
	
	/* extract densiy information */
	double rhos = gsol.getrho();   magma[i].setrhos(rhos);
	double rhol = gliq.getrho();   magma[i].setrhol(rhol);
	double drho = rhos - rhol;
	
	/* calc Darcy flux */
	if (phih > mfcrit){ phih = mfcrit; }
	double k = (D*D)/300 * phih*phih;
	v_perc[i] = (1-phih) * k/etal0 * drho*g;
	
	// for (int j=0; j<(int)tot.size(); j++){ cout << tot[j] << "\t"; } cout << endl;
    }

    cout << "Solved percolation velocity up to " << imax << endl;

    return v_perc;
}

/* compaction */
void magma_ocean::compact(double dt, const tensor1d<double>& cold){
    int m_comp = magma[0].get_meltC().size();
    tensor1d<double> mass_spec = magma[0].get_masvec();
    
    /* compact the rigid layer */
    double dr = magma[1].getr() - magma[0].getr();
    
    /* 1. first calculate effective advection velocity */
    tensor1d<double> v_eff(0.0, n);
    double dc = c_w[0] - cold[0];
    if (dc < 0){ v_eff[0] = -dc/dt * M_layer[0]/(4*pi*r_stag[0]*r_stag[0]) / (magma[0].getrho() * cold[0]); }
    else{        v_eff[1] = -dc/dt * M_layer[0]/(4*pi*r_stag[0]*r_stag[0]) / (magma[0].getrho() * cold[1]); }
    
    for (int i=1; i<=isep; i++){
	dc = c_w[i] - cold[i];
	    
	double rhup = magma[i].getrho(), rhdn = magma[i-1].getrho();
	double dMw  = dc/dt * M_layer[i];
	if (v_eff[i-1]>0){ dMw -= 4*pi*r_stag[i-1]*r_stag[i-1] * v_eff[i-1] * rhdn * cold[i-1]; }
	if (v_eff[i]  <0){ dMw -= 4*pi*r_stag[i-1]*r_stag[i-1] * v_eff[i]   * rhup * cold[i];   }

	if (v_eff[i] < 0 and dMw < 0){ cout << " double counting! P = " << magma[i].getP()/1e9 << endl; }
	if (dMw > 0){ v_eff[i+1] = -dMw / (4*pi*r_stag[i]*r_stag[i] * magma[i+1].getrho() * cold[i+1]); }
	else        { v_eff[i]   = -dMw / (4*pi*r_stag[i]*r_stag[i] * magma[i].getrho()   * cold[i]);   }
	
	// cout << i << " " << v_perc[i] << "\t - " << v_eff[i-1] << "\t" << v_eff[i] << "\t" << v_eff[i+1] << "\t" << endl;
    }
    
    
    /* 
       2. transport melt
     */
    bool anyupward = false;
    int  div = 10;
    for (int step = 0; step < div; step++){
	double dt_div = dt/div;
	
	for (int i=0; i<=isep; i++){
	    double           r  = -v_eff[i]*dt_div/dr;
	    tensor1d<double> nm = magma[i].get_meltC();
	    tensor1d<double> ns = magma[i].get_solidC();
	    
	    tensor1d<double> transport = nm*abs(r);
	    double tmass = transport*mass_spec, r_compensate;
	    
	    /* for heat flux */
	    double dP = magma[i].getdP();
	    /* b/c dT is a critical part of this model
	       and yet is based on a very unstable calculation, 
	       the results are double checked: */
	    double mf1  = 0.0;
	    double plus = 0.;
	    if (i != (n-1)){ mf1  = magma[i+1].melt_fraction(); }
	    
	    int itrans;
	    if (r>0 and i>0){   // downward transport
		if (r>1){ r = 1.; }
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
		// cout << i << "  " << r << " dn: " << r_compensate << "  --  " << endl;
		
            
	    }else if (r<0){ //  and i!=(isep)){ // upward transport
		// }else if (r<0 and i<(n-1)){ // upward transport
		
		r = abs(r);  anyupward = true;
		if (r>1){ r = 1.; }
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

		// if (step == 0){ cout << i << "  " << -r << " up: " << r_compensate << endl; }
		

	    }else{
		continue;
	    }
	}
    }
    
    /* homogenize the system */
    record_totalC(3.);
    if (magma[n-5].melt_fraction() < 0.5){ therm_structure_liq(magma[n-1].getT()); }
    
    return;

}
void magma_ocean::homogenize(){
    /* 1. find `isep` (the top of the mushy layer) 
    for (int i=(n-1); i>=0; i--){
	if (magma[i].melt_fraction() < mfcrit){
	    cout << "mo_system, homogenize: isep = " << isep << " -> " << i << endl;
	    isep = i;
	    break;
	}
    }
    */

    /* 2. add up the composition of the magma ocean */
    int               m_comp = (int)magma[0].get_meltC().size();
    tensor1d<double>  tot_comp(0.0, m_comp);
    double            M_tot_liq = 0., Mw_tot_liq = 0.;
    for (int i=(isep+1); i<n; i++){
        tot_comp  += magma[i].get_totalC();
	M_tot_liq += M_layer[i];
	Mw_tot_liq += c_w[i] * M_layer[i];
    }
    
    /* 3. separate melt and solid 
       ... each_comp: composition per unit mass (kg) */
    tensor1d<double>  each_comp = tot_comp/M_tot_liq;
    tensor1d<double>  each_melt(0.0, m_comp);
    for (int j=m_comp-3; j<m_comp; j++){
        each_melt[j] = each_comp[j];
        each_comp[j] = 0.0;
    }
    
    /* 4. re-assign to each grid */
    for (int i=(isep+1); i<n; i++){
        magma[i].set_meltC(each_melt  * M_layer[i]);
        magma[i].set_solidC(each_comp * M_layer[i]);
    }

    
    /* 5. homogeneize volatile concentration in upper MO layer */
    for (int i=isep+1; i<n; i++){ c_w[i] = Mw_tot_liq / M_tot_liq; }
    cout << "UM: " << scientific << Mw_tot_liq << "\t";
    
    /* 6. homogeneize volatile concentration within BMO */
    M_tot_liq = 0.; Mw_tot_liq = 0.;
    for (int i=0; i<ibmo; i++){
	M_tot_liq  += M_layer[i];
	Mw_tot_liq += c_w[i] * M_layer[i];
    }    
    for (int i=0; i<ibmo; i++){ c_w[i] = Mw_tot_liq / M_tot_liq; }
    cout << " bmo: " << Mw_tot_liq << "\t";
    
    // check total water amount change
    Mw_tot_liq = 0.;
    for (int i=0; i<n; i++){ Mw_tot_liq += c_w[i] * M_layer[i]; }
    cout << Mw_tot_liq << "\t homogenized. isep: " << isep << endl;

    return;
}
void magma_ocean::record_totalC(double t){ // 0713
    int m_comp = magma[0].get_meltC().size();

    tensor1d<double> totC(0.0, m_comp);
    for (int i=0; i<n; i++){
	tensor1d<double> here = magma[i].get_totalC();
	totC += here;
    }
    
    ofstream fout("./record3.txt", ios::app);
    fout << t << "\t";
    for (int j=0; j<m_comp; j++){ fout << totC[j] << "\t"; }
    fout << endl;
    fout.close();

    return;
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

    // therm_structure_liq(magma[n-1].getT());
    
    string dlr = "\t";
    for (int i=0; i<n; i++){
	double cc = c_w[i];
	if (std::isnan(cc)){ cc = 1.; }
	
        fout << fixed      << setprecision(6)  << magma[i].getr() << dlr;
	fout << scientific <<                     magma[i].getP() << dlr;
        fout << fixed      << setprecision(14) << magma[i].getT() << dlr << magma[i].getalpha() << dlr << flush;
        fout << magma[i].melt_fraction() << dlr << cc << dlr << flush;
        
        /* calculate Mg# = Mg/(Mg+Fe) */
        Matrix<double>    masst   = magma[i].get_massm();
        tensor1d<double>  n_solid = magma[i].get_solidC();
        tensor1d<double>  n_melt  = magma[i].get_meltC();
	
        tensor1d<double>  es = masst*n_solid,  em = masst*n_melt;
        fout << fixed << setprecision(6) << es[0]/(es[0]+es[2]+1e-3) << dlr << em[0]/(em[0]+em[2]+1e-3) << dlr << flush;
        
        /* composition */
	fout << setprecision(12);
        for (int j=0; j<(int)n_solid.size(); j++){ fout << n_solid[j]+n_melt[j] << dlr << flush; }
        
        /* density */
	double rhos = magma[i].getrhos();
	if (std::isnan(rhos)){ rhos = 1.; }
        fout << magma[i].getrho()  << dlr << rhos  << dlr;
        fout << magma[i].getrhol() << dlr << magma[i].getCp()   << dlr;
	
        /* recalc melt fraction */
        double v_mel = (n_melt[4]*11.3 + n_melt[5]*12.5 + n_melt[6]*22.67)*1.03;
        tensor1d<double> v_sol(0.0, 3);
        v_sol[0] =(n_solid[0]*2+n_solid[2] +n_solid[3]+n_solid[5]           )*11.3;
        v_sol[1] =(n_solid[1]*2+            n_solid[4]+n_solid[6]           )*12.5;
        v_sol[2] =(n_solid[0]  +n_solid[1] +n_solid[2]+n_solid[3]+n_solid[4])*22.67;
        fout << v_mel/(v_mel+v_sol.sum() + 1e-3) << endl;
        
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
    cout << "output done. The total system composition fyi: " << endl;

    // check results
    int               m_comp = (int)magma[0].get_meltC().size();
    tensor1d<double>  tot_comp(0.0, m_comp);

    for (int i=0; i<n; i++){
	tot_comp += magma[i].get_totalC();
    }
    for (int j=0; j<m_comp;j++){ cout << tot_comp[j] << "\t"; }
    cout << endl;
    
}


void magma_ocean::read_input(string filename){
    ifstream fin(filename);
    if (!fin){ cout << "Error in mo_system.cpp (read_input): Failed to open " << filename << endl;}

    int i = 0;
    
    while(!fin.eof()){
	double tmp, ra, Pa, Ta, ala, mfa, cwa;
	fin >> ra >> Pa >> Ta >> ala >> mfa >> cwa >> tmp >> tmp;
	
	tensor1d<double> n_tmp = magma[0].get_totalC();
	tensor1d<double> n_sol(0.0, n_tmp.size());
	tensor1d<double> n_liq(0.0, n_tmp.size());
	for (int j=0; j<(int)n_sol.size()-3; j++){ fin >> n_sol[j]; }
	for (int j=4; j<(int)n_liq.size()  ; j++){ fin >> n_liq[j]; }
	
	/* set T, cw, n_comp */
	magma[i].setT(Ta);
	c_w[i] = cwa;
	magma[i].set_solidC(n_sol);
	magma[i].set_meltC(n_liq);

	double rho, rhos, rhol;
	fin >> rho >> rhos >> rhol >> tmp >> tmp;
	magma[i].setrho( rho);
	magma[i].setrhos(rhos);
	magma[i].setrhol(rhol);
	
	if (i%10==0){ cout << i << "\t" << magma[i].getr() << "\t" << Ta << "\t" << mfa << endl; 
	}
	
	/* prepare to read next line */
	i++;
	if (i > (n-1)){ break; }
    }

    /* temporarily set Tsurf as Tpotl  */
    Tsurf = magma[n-1].getT();
    
    /* set isep (mushy layer) */
    for (int i=(n-1); i>=0; i--){
	if (magma[i].melt_fraction() < mfcrit){ isep = i; break; }
    }
    find_rigid_boundary();
    cout << "mo_system.cpp, read input: isep = " << isep << endl;


    // for (int i=isep-5; i<n; i++){ magma[i].set_Tsolidus();
    // 	double TT = calc_Trheo(i, mfcrit); cout << i << "\t" << magma[i].getP()/1e9 << "\t" << TT << endl; }
    
#pragma omp parallel for
    for (int i=isep; i>=0; i--){
	magma[i].set_Tsolidus();
	magma[i].Gibbsmin_CG(); cout << "*" << flush;
    }
    cout << endl;
    
    percolation_velocity(D_matrix);
    
    // set Tfront_above
    isep_calced = isep;
    magma[isep].set_Tsolidus();
    double Tisep = magma[isep].getT();
    double Trheo = calc_Trheo(isep, mfcrit);
    Tfront_above = Trheo - magma[isep].adiabat()*magma[isep].getdP();
    magma[isep].setT(Tisep);
    cout << "Trheo [" << isep << "] = " << Trheo << endl;
    
    // set Trheo_above
    magma[isep+1].set_Tsolidus();
    Trheo_above  = calc_Trheo(isep+1, mfcrit);
    cout << "        T[" << isep   << "] = " << magma[isep].getT() << "\t" << magma[isep].adiabat()*magma[isep].getdP() << endl;
    cout << "setting T[" << isep+1 << "] = " << Tfront_above << " -> " << Trheo_above << endl;

    magma[isep].Gibbsmin_CG();

    // for i > isep
    therm_structure_liq(magma[n-1].getT());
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


void magma_ocean::therm_structure_liq(double Tpotl){
    /* given the mantle potential tempeature, solve for the temperature structure
       of magma ocean up to the depth of r_rigid */
    double T  = Tpotl, dT = 0.0, mf_up = 0.; // magma[n-1].getT(), dT = 0.0;
    
    /* rigid magma ocean region does NOT follow adiabat gradient... */
    cout << "therm_structure_liq() to " << isep << endl;
    for (int i=n-1; i>(isep+1); i--){
        T += dT;
        cout << i << "\t";
	
        magma[i].setT(T);     /* set T calced from adiabat gradient */
        magma[i].Gibbsmin_CG();
        
        /* T & P for the next grid */
        double dP = magma[i].getdP();
        dT = magma[i].adiabat()*dP;   /* adiabat */

	if (magma[i].melt_fraction() > 0 and magma[i].melt_fraction() < 1){
	    /* Compute rhos/rhol from the converged composition so that
	       melt_fraction() remains consistent after calc_Trheo returns */
	    tensor1d<double> tot = magma[i].get_totalC();  int m_comp = tot.size();
	    tensor1d<double> sol_only(0.0, m_comp-3), liq_only(0.0, 3);
	    for (int j=0; j < (int)sol_only.size(); j++){ sol_only[j] = tot[j]; }
	    for (int j=0; j < (int)liq_only.size(); j++){ liq_only[j] = tot[j + m_comp - 3]; }
	    
	    gcell gsol(0.0, T, magma[i].getP(), 0.0, sol_only, "spec_sol_only.txt");
	    gcell gliq(0.0, T, magma[i].getP(), 0.0, liq_only, "spec_liq_only.txt");
	    // cout << sol_only.size() << "\t" << liq_only.size() << "\t" << Tnew << "\t";
	    // for (int j=0; j<(int)tot.size(); j++){ cout << tot[j] << "\t"; } cout << endl;
	    
	    gsol.Gibbsmin_CG_rho();
	    gliq.Gibbsmin_CG_rho();
	    
	    magma[i].setrhos(gsol.getrho());
	    magma[i].setrhol(gliq.getrho());
	}

        /* b/c dT is a critical part of this model
           and yet is based on a very unstable calculation, 
           the results are double checked: */
        double mf   = magma[i].melt_fraction();
        double mf1  = 0.0;
        double plus = 0.;
        if (i != (n-1)){ mf1  = magma[i+1].melt_fraction(); }
	
	while ((i<30 and (mf1-mf) > 0.025) or (dT<5 or dT>150)){
	    plus++;
	    dT= magma[i].recalc_adiabat(plus)*dP;
	    cout<<"rev: dT = "<<dT<<endl;
	    dT =7.5;
	    break;
	}
	
	cout << T << "\t" << mf << endl;
	if (mf < 0.4){
	    double P = magma[i].getP(), Pup = magma[i+1].getP();
	    cout << Tpotl << "\t" << (Pup + (P-Pup) * (mf_up - 0.4)/(mf_up - mf))/1e9 << " . " << endl;
	    
	    magma[i].setT(T+50);
	    magma[i].Gibbsmin_CG();
	    break;	    
	}

	// save melt fraction
	mf_up = mf;
        // cout << "P = " << setw(7) << magma[i].getP()/1e9 << " -phi: " << mf << endl;
    }
}
 
void magma_ocean::set_adiabat(double Tpotl){
    /* from the mantle potential tempeature, 
       calculate the adiabatic temperature structure above r_rigid */

    int inew = isep;   // new isep for Tpotl
    
    /* magma ocean region follows adiabatic profile... */
    double T = Tpotl, dT = 0.0, mf_up = 0., mf;
    for (int i=n-1; i>=140; i--){
	/* save melt fraction */
	mf_up = mf;
	
	/* set T calced from adiabat gradient */
	double Tnew = T+dT;
        magma[i].setT(Tnew);
	magma[i].set_Tsolidus();
        magma[i].Gibbsmin_CG();
	
	if (magma[i].melt_fraction() > 0 and magma[i].melt_fraction() < 1){
	    /* Compute rhos/rhol from the converged composition so that
	       melt_fraction() remains consistent after calc_Trheo returns */
	    tensor1d<double> tot = magma[i].get_totalC();  int m_comp = tot.size();
	    tensor1d<double> sol_only(0.0, m_comp-3), liq_only(0.0, 3);
	    for (int j=0; j < (int)sol_only.size(); j++){ sol_only[j] = tot[j]; }
	    for (int j=0; j < (int)liq_only.size(); j++){ liq_only[j] = tot[j + m_comp - 3]; }
	    
	    gcell gsol(0.0, Tnew, magma[i].getP(), 0.0, sol_only, "spec_sol_only.txt");
	    gcell gliq(0.0, Tnew, magma[i].getP(), 0.0, liq_only, "spec_liq_only.txt");
	    // cout << sol_only.size() << "\t" << liq_only.size() << "\t" << Tnew << "\t";
	    // for (int j=0; j<(int)tot.size(); j++){ cout << tot[j] << "\t"; } cout << endl;
	    
	    gsol.Gibbsmin_CG_rho();
	    gliq.Gibbsmin_CG_rho();
	    
	    magma[i].setrhos(gsol.getrho());
	    magma[i].setrhol(gliq.getrho());
	}
	
	mf = magma[i].melt_fraction();
	
	cout << i << "\t" << magma[i].getP() << "\t" << Tnew << "\t" << mf << endl;
	/* tensor1d<double> nn = magma[i].get_totalC();
	   cout << i << "\t" << magma[i].getP() << "\t" << Tnew << "\t" << mf << "\t";
	   for (int j=0; j<(int)nn.size(); j++){ cout << nn[j] << "\t"; }
	   cout << magma[i].getrhos() << "\t" << magma[i].getrhol() << endl; */
	
	if (mf < 0.4){
	    double P = magma[i].getP(), Pup = magma[i+1].getP();
	    cout << Tpotl << "\t" << (Pup + (P-Pup) * (mf_up - 0.4)/(mf_up - mf))/1e9 << endl;
	    return;
	    // exit(2);
	}
				
	
        /* dT for the next grid */
	double dP = magma[i].getdP();
	T     = Tnew;                     /* update T           */
        dT    = magma[i].adiabat()*dP;    /* adiabat            */
	mf    = magma[i].melt_fraction();
	
	
    }
    
    /* transition into mushy layer below i<isep */
    for (int i=isep; i<(inew+1); i++){
	double Tnew  = calc_Trheo(i, mfcrit);
	magma[i].setT(Tnew);
	magma[i].Gibbsmin_CG();
    }
    
    /* reset isep */
    isep = inew;
    
}

