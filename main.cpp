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
    
    string folder = "./res-plot-C2H4_v12/";
    // string folder = "./res-plot-C2H4_0" + to_string(int(Mp/ME*10)) + "/";
    // folder = "./res-plot-C2H4_nok/";
    
    int yr_now = 9000;
    if (yr_now > 0){
	grid.read_input(folder + "system" + to_string(yr_now) + ".txt");
	grid.output(folder + "system" + to_string(yr_now) + "A.txt");
    }
    else{
	/* save initial condition */
	grid.output(folder + "system" + to_string(yr_now) + ".txt");
    }
    
    /* solve for cooling */
    int IMAX = 4, dyr = 5;
    for (int i=0; i<IMAX; i++){
	if (yr_now >= 1000) { dyr = 10; }
	if (yr_now >= 10000){ dyr = 20; }
	if (yr_now >= 50000){ dyr = 100; }
	if (yr_now >= 100000){ dyr = 200; }
	
	yr_now += dyr;
	cout << endl << yr_now << " year. " << endl;
	
	double dt = dyr*yr2sec;
	grid.next((double)(dt));

	grid.record_totalC(yr_now);
	
	if (i%10 == 9  or yr_now <= 2000){
	    string filename = folder + "system" + to_string(yr_now) + ".txt";
	    grid.output(filename);
	}
    }

    string filefinal = folder + "system" + to_string(yr_now) + ".txt";
    grid.output(filefinal);
}

/* test mass balance
    tensor1d<double> n_try(0.0, 7);
    n_try[0] = 150;  n_try[1] = 30;  n_try[2] = 120;  n_try[3] = 20;
    gcell gtry(200e3, 1800, 5e9, 0.1e9, n_try, file_species);
    gtry.Gibbsmin_CG();
    tensor1d<double> n_best = gtry.get_totalC();
    for (int j=0; j<7; j++){ cout << n_best[j] << "\t"; }
    exit(2);
*/
/*
    string ltry = "molecule_simple.txt";
    string ltry_wliq = "molecule_test2.txt";
    
    tensor1d<double> nt(0.0, 7);
    nt[0] = 100;  nt[1] = 10;  nt[2] = 10; nt[3] = 1;
    
    MoleculeData_G    slist(ltry, Tpotl, 22e9);
    MoleculeData_G    sliqq(ltry_wliq, Tpotl, 22e9);
    gibbsminCG        resP(sliqq, nt);
    tensor1d<double>  nbest = resP.getnbest();

    for (int j=0; j<7; j++){ cout << nbest[j] << "\t"; }
    cout << endl;

    massBalance massb(slist);
    Matrix<double> massm = massb.get_massBalance().transpose();
    
    nt.resize(0.0, 7);
    nt[4] = 757.136205;  nt[5] = 89.04;  nt[6] = 557.084;
    gcell gtry(200e3, Tpotl, 17.521169e9, 0.1e9, nt, ltry);
    
    gtry.set_Tsolidus();  
*/
