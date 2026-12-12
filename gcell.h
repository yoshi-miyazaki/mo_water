/*
  gcell.h
  - header file for class "mantle" to solve magma ocean solidication
  
  Created by Yoshi Miyazaki on Apr 17, 2017
 */

#ifndef MO_gcell
#define MO_gcell

#include <tuple>
#include <chrono>
#include <algorithm>
#include <omp.h>
#include "../mo_thermodynamics/CGgibbsmin.h"
#include "../const.h"
#include "const_MO.h"

const int is_settle = 0;
const int is_compact = 0;

/*--------------------------------------------------------------------------
 // Def of class: gcell
 ---------------------------------------------------------------------------*/
class gcell{
 public:
    gcell();
    gcell(const double r0, const double T0, const double P0, const double dP0,
          const tensor1d<double> n_init, const string s_list);
    gcell operator=(const gcell&);  /* assginment */
    
    void             setr(double r0){ r = r0;};
    void             setT(double T0){ T = T0;};
    void             setP(double P0){ P = P0;};
    void             setdP(double d0){ dP = d0;};
    void             setrho(double rho0) { rho  = rho0; };
    void             setrhos(double rho0){ rhos = rho0; };
    void             setrhol(double rho0){ rhol = rho0; };
    void             set_list(string _s);
    void             set_meltC (tensor1d<double> _v){ n_melt = _v; };
    void             set_solidC(tensor1d<double> _v){ n_solid= _v; };
    
    double           getr(){return r;};
    double           getT(){return T;};
    double           getP(){return P;};
    double           getdP(){return dP;};
    double           getTsol()   {return Tsol;  };
    double           getrho()    {return rho;   };
    double           getrhos()   {return rhos;  };
    double           getrhol()   {return rhol;  };
    double           getalpha()  {return alpha; };
    double           getCp()     {return Cp; };
    double           getdphidT() {return dphidT; };
    Matrix<double>   get_massm() {return massm;  };
    tensor1d<double> get_meltC() {return n_melt; };
    tensor1d<double> get_solidC(){return n_solid;};
    tensor1d<double> get_totalC(){return n_melt+n_solid;};
    tensor1d<double> get_masvec(){return mass_spec;};
    string           get_list()  {return list_txt;};
    
    double           melt_fraction();
    double           adiabat();
    void             set_Tsolidus();
    
    void             Gibbsmin_CG(int mode = 0);
    void             Gibbsmin_CG_rho();
    bool             issame_equili_species(tensor1d<double>&, tensor1d<double>&);
    
    void             find_pointer();
    double           recalc_adiabat(double plus = 10);

    // move to private
    double           set_Tsolidus_rnpv();
    
 private:
    double           r;
    double           T;
    double           P;
    double           dP;
    double           rho;
    double           rhos;
    double           rhol;
    double           alpha;
    double           Cp;        // J/(K*kg)
    double           dphidT;
    double           Tsol;
    
    int              m_comp;    // size of n_melt & n_solid
    string           list_txt;
    Matrix<double>   massm;
    tensor1d<double> n_melt;
    tensor1d<double> n_solid;
    tensor1d<double> mass_spec;

    // material properties
    int              iMgSiO3, iFeSiO3, iMgO, iFeO;
    double           P_olivine = 12e9;
    double           P_upper   = 26e9;
    tensor1d<double> W0;
    
    void             adjust_zero(tensor1d<double>&);
    void             add_liquid_species(vector<string>&, tensor1d<double>&, tensor1d<double>&);
    tensor1d<double> restore_org_composition(tensor1d<double>&, vector<string>&);
    tuple<vector<string>, tensor1d<double>> which_solid_species(tensor1d<double>&);
    
    double           eq_pvprc(const double, const tensor1d<double>&);
    double           eq_rnpv (const double, const tensor1d<double>&);
    tuple<double,double,double>        deltamu(const tensor1d<double>&, const double, const double);
    tuple<string,double,double,double> deltamu_rnpv(const tensor1d<double>&, const double, const double);
    tuple<tensor1d<double>, bool>      Newton(    const tensor1d<double>&, const tensor1d<double>&);
    tuple<tensor1d<double>, bool>      Newton_exp(const tensor1d<double>&, const tensor1d<double>&);

};

/*--------------------------------------------------------------------------
 // Def of class: magma_ocean
 ---------------------------------------------------------------------------*/
class magma_ocean{
 public:
    magma_ocean(const int&, const double&, const double &, const double&, const double&, const initcomp&);
    void  next(double);
    void  output(string);
    void  read_input(string);
    
    void  setTsurf(double Ts){ Tsurf = Ts; }
    void  setTcore(double Tc){ Tcore = Tc; }
    void  record_totalC(double);
    
    double getTcore(){ return Tcore; }
    
 private:
    double            etal0  = 10.;
    double            mfcrit = 0.4;
    double            dH     = 1e6;
    double            Lboun  = 50e3;
    
    int               n;
    tensor1d<gcell>   magma;
    tensor1d<double>  r_stag;
    tensor1d<double>  r2_stag;
    tensor1d<double>  v_perc;
    tensor1d<double>  c_w;
    tensor1d<double>  M_layer;
    
    int              isep;   // the top cell of
    int              ibmo;   // 

    double           kappa_prev;
    
    // atmosphere & core temperatuers
    double           Tsurf;
    double           Tcore;
    
    //
    int              isep_calced;
    double           Trheo_above;
    double           Tfront_above;

    // planetary parameters
    double           D_matrix;
    double           g;
    
    /* atmosphere related */
    tensor1d<double> v_Fconv;
    tensor1d<double> v_Tsurf;
    tensor1d<double> T_Gibbs;  /* T at which Gibbsmin was last run per cell */

    void                   read_Fconv_Tsurf(string);
    double                 Tsurf2F(double);
    tuple<double, double>  calc_Tsurf(double, double);
    tuple<double, double>  df_surf(double, double, double);
    
    /* density & thermal stucture */
    double  calc_density_BM(double);
    void    therm_structure(double);
    void    therm_structure_liq(double);

    /* mantle thermal evolution */
    void    set_adiabat(double);
    void    set_rigid_boundary(double);
    double  find_rigid_boundary();
    double  solid_convection(double, double, double);
    double  heat_capacity(double, double);
    double  calc_Trheo(int, double);
    double  calc_Trheo(int, double, double, double);
    double  Tpotl_at_Prheo(double);
    
    void    compact(double, const tensor1d<double>&);
    tensor1d<double>  percolation_velocity(double);
    
    /* old functions */
    void    grain_settle();
    void    homogenize();
    
    /* solver */
    double quadratic_root      (double, double, double);
    void   solve_Crank_Nicolson(tensor1d<double>&, tensor1d<double>&, tensor1d<double>&, tensor1d<double>&);
    void   solve_tridiag       (tensor1d<double>&, tensor1d<double>&, tensor1d<double>&, tensor1d<double>&);
    void   solve_explicit      (tensor1d<double>&, tensor1d<double>&, tensor1d<double>&, tensor1d<double>&);
    
};

#endif
