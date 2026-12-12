#include "../mo_thermodynamics/CGgibbsmin.h"

const double g  = 9.8;
const double rE = 6371.e3;

class mo_system{
public:
    mo_system(int, double);

    void   calc_adiabat(double);
    double calc_phi(double, double, double);
    double calc_grad(  int, double, double);
    double calc_dT (   int, double, double, double, double);
    void   next(double, double, double);
    void   output(string);
    
private:
    tensor1d<double>  z;
    tensor1d<double>  P;
    tensor1d<double>  T;
    tensor1d<double>  phi;
    tensor1d<double>  rho;

    
    tensor1d<double>  Tsol;
    tensor1d<double>  Tliq;
    tensor1d<double>  Trheo;

    double zrheo;
    
    /* mantle thermodynamic paramters */
    double K0d   = 4.,   K0 = 120e9,  rho0 = 3600;
    double alph0 = 4e-5, Cp = 1000;
    double kappa = 1.e-6;

    /* melting related parameters */
    double drho = 300, dH = 4e5;
};
