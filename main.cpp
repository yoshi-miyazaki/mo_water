#include "./gcell.h"

const double rE = 6371e3;

int main(){
    int    N = 200;
    double zbot = 2900e3;
    
    
    /* composition */
    string           file_species     = "molecule_simple.txt";
    string           file_composition = "n_pyrolite.txt";    
    MoleculeData_G   list_species(file_species, 273.15, 1e5);
    initcomp         n_init(file_composition, list_species);

    for (int i=0; i<50; i++){
	double Tpotl = 2500 + (double)i*10;
	magma_ocean grid(N, rE-zbot, rE, Tpotl, n_init);
	
	grid.output("./adiabat_up/system" + to_string(int((Tpotl-1500)*.1)) + ".txt");
    }
    

}
