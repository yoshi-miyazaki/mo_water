#include "./gcell.h"




int main(){
    int    N = 200;
        
    /* set planetary parameters */
    const double Mp = 1. * ME; // ME
    const double rp = rE * pow(Mp/ME, 0.26); // rE;
    const double g  = G*Mp/(rp*rp);
    const double zbot = 2900e3 * rp/rE; // 2900e3;

    cout << rp << "\t" << zbot << endl;
    
    /* set initial condition */
    double Tpotl = 2900;
    
    /* composition */
    string           file_species     = "molecule_simple.txt";
    string           file_composition = "n_pyrolite.txt";    
    MoleculeData_G   list_species(file_species, 273.15, 1e5);
    initcomp         n_init(file_composition, list_species);
    
    magma_ocean grid(N, rp-zbot, rp, g, Tpotl, n_init);
    
    // string folder = "./res-plot-C2H10_CHILI/";
    // string folder = "./res-plot-C2H4_0" + to_string(int(Mp/ME*10)) + "/";
    string folder = "./res-plot-C2H4_1216/";
    
    int yr_now = 0;
    if (yr_now > 0){
	grid.read_input(folder + "system" + to_string(yr_now) + ".txt");
    }
    else{
	/* save initial condition */
	grid.output(folder + "system" + to_string(yr_now) + ".txt");
    }
    
    /* solve for cooling */
    int IMAX = 30000, dyr = 10;
    for (int i=0; i<IMAX; i++){
	// if (i>99){ dyr = 100; }
	yr_now += dyr;
	cout << endl << yr_now << " year. " << endl;
	
	double dt = dyr*yr2sec;
	grid.next((double)(dt));
	
	if (i%1 == 0){
	    string filename = folder + "system" + to_string(yr_now) + ".txt";
	    grid.output(filename);
	}
    }

}
