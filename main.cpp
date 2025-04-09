#include "./gcell.h"

const double rE = 6371e3;

int main(){
    int    N = 200;
    double zbot = 2900e3;
    
    /* set initial condition */
    double Tpotl = 3050;
    
    /* composition */
    string           file_species     = "molecule_simple.txt";
    string           file_composition = "n_pyrolite.txt";    
    MoleculeData_G   list_species(file_species, 273.15, 1e5);
    initcomp         n_init(file_composition, list_species);
    
    magma_ocean grid(N, rE-zbot, rE, Tpotl, n_init);

    string folder = "./res-plot-C1H05/";
    
    int yr_now = 0;
    if (yr_now > 0){
	grid.read_input(folder + "system" + to_string(yr_now) + ".txt");
    }
    else{
	/* save initial condition */
	grid.output(folder + "system" + to_string(yr_now) + ".txt");
    }
    
    /* solve for cooling */
    int IMAX = 3000, dyr = 10;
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
