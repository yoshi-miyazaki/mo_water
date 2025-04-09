/*
  Trheo.cpp
  - calcaulte T where phi = 0.4 for various depth
 */

#include "./gcell.h"

int main(){

    /* prepare composition */
    string           file_species     = "molecule_upper.txt";
    string           file_composition = "n_pyrolite.txt";    
    MoleculeData_G   list_species(file_species, 273.15, 1e5);
    initcomp         init(file_composition, list_species);
    tensor1d<double> n_init = init.getmole();
    
    int N = 135;

    for (int i=5; i<30; i++){
	double P = 1e9 + (double)i*1e9, dP = 1.e9, r = 1000e3;	
	double T0 = 1600;
	gcell  box(r, T0, P, dP, n_init, file_species);
	
	box.Gibbsmin_CG();
	double mf0 = box.melt_fraction();
	
	double T1 = 3600;
	box.setT(T1);
	box.Gibbsmin_CG();
	double mf1 = box.melt_fraction();
	
	while (T1 - T0 > 0.01){
	    double TA = (T0 + T1)*.5;
	    box.setT(TA);
	    box.Gibbsmin_CG();
	    double mfA = box.melt_fraction();

	    if (mfA > 0.4){ T1 = TA;  mf1 = mfA; }
	    else          { T0 = TA;  mf0 = mfA; }
	}
	cout << P/1e9 << "\t GPa. " << T0 << "\t" << T1 << "\t" << mf0 << "\t" << mf1 << endl;
    }
    
}
