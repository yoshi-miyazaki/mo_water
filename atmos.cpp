/*
  atmos.cpp
  
  ... functions related to atmosphere overlying magma ocean
 */
#include "gcell.h"

void magma_ocean::read_Fconv_Tsurf(string filename){
    /* 
       This function reads and stores the output of ./mo_atmos/plot_flux.py 
       
       The relation between Fconv and Tsurf is calculated using petitRADTRANS
       in plot_flux.py
    */
    
    ifstream fin(filename);
    if (!fin){ cout << "Error in atmos.cpp: Failed to open " << filename << endl;}
    
    /* read line by line */
    while (!fin.eof()){
	double aconv, bsurf, tmp, tmp2;
	// fin >> tmp >>  bsurf >> tmp2 >> aconv; // old version
	fin >> bsurf >> aconv >> tmp;
	if (bsurf == 0){ break; } // in case eof() is not working
	
	v_Fconv.push_back(aconv);
	v_Tsurf.push_back(bsurf);
    }
    fin.close();
    
    cout << filename << " read. Fconv : " << v_Fconv.min() << " / " << v_Fconv.max() << endl;
}

double magma_ocean::Tsurf2F(double Ts){
    /* 
       Using the data stored in v_Fconv and v_Tsurf, 
        this function returns the surface temperature
       inferred from the atmospheric model
     */
    if (Ts > v_Tsurf[0]){ cout << "atmos.cpp: Tsurf2F -- error Tsurf out of range. Ts = " << Ts << endl; }
    
    double F_now = 0.;
    for (int k=0; k<(int)v_Tsurf.size()-1; k++){
	// search for appropriate data section and interpolate 
	if (Ts < v_Tsurf[k] and Ts > v_Tsurf[k+1]){
	    F_now = v_Fconv[k] - (v_Fconv[k]-v_Fconv[k+1])*(v_Tsurf[k] - Ts)/(v_Tsurf[k] - v_Tsurf[k+1]);
	    break;
	}
    }
    
    return F_now;
}

tuple<double, double> magma_ocean::calc_Tsurf(double Tpotl, double Lm){
    /* 
       Using the bisection search, 
       this function returns the surface temeprature that matches
       convective heat flux (Fconv) and atmoshperic radiative heat flux (Frad)
       
       Also see df_surf()
     */
    
    double T0 = Tpotl - 1000,    T1 = Tpotl- 1e-10;
    double df0, df1, F0, F1;
    tie(df0, F0) = df_surf(T0, Tpotl, Lm);
    tie(df1, F1) = df_surf(T1, Tpotl, Lm);
    
    double eps = 0.01;
    cout << "bisection: " << df0 << "\t" << df1 << endl;
    while (T1-T0 > eps){
	double TA = (T0+T1)*.5, dfA, FA;
        tie(dfA, FA) = df_surf(TA, Tpotl, Lm);

	if (df0*dfA < 0){ T1 = TA;  df1 = dfA;  F1 = FA;}
	else          { T0 = TA;    df0 = dfA;  F0 = FA;}
    }
    // cout << F0 << "\t" << df0 << endl;
    
    return forward_as_tuple((T0+T1)*.5, (F0+F1)*.5);
}

tuple<double, double> magma_ocean::df_surf(double Ttmp, double Tpotl, double Lm){
    /* liquid viscosity */
    double etal  = 0.00024 * exp(4600/(Tpotl-1000.));
    
    double alpha = 3.3e-5, rho0  = magma[n-1].getrho();
    double k     = kappa*rho0*CpSi;
    double Ra    = alpha*rho0*g*(Tpotl-Ttmp)*(Lm*Lm*Lm)/(kappa*etal);
    double Fconv = 0.089*k*(Tpotl-Ttmp)/Lm*pow(Ra,1.0/3);

    double Frad  = Tsurf2F(Ttmp);
    
    return forward_as_tuple(Fconv-Frad, Fconv);
}
