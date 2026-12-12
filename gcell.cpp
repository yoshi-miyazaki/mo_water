/*
  gcell.cpp
  - grid for magma ocean solidification
  
  created by Yoshi on 2017, Apr 20
*/

#include "gcell.h"

/* gcell class ---------------------------------------------------*/
gcell::gcell(){
    r = 0; T = 0; P = 0; dP = 0; n_melt.resize(0); n_solid.resize(0); list_txt = "";
}
gcell::gcell(const double r0, const double T0, const double P0, const double dP0,
             const tensor1d<double> n_init, const string s_list){
    r = r0;  T = T0;  P = P0;  dP = dP0;  Cp = CpSi;
    alpha = 3e-5;     Tsol = 0.;   
    
    list_txt = s_list;
    /* for initialization, put all components in solid */
    n_melt = n_init;   m_comp = n_melt.size();  
    n_solid.resize(0.0,m_comp);  /* and put 0 for all melt components */

    /* store molar mass of each species */
    MoleculeData_G _md(list_txt,T0,P0);
    mass_spec.resize(0.0,m_comp);
    for (int i=0; i<m_comp; i++){ mass_spec[i] = _md[i].getWeight(); }
    
    /* store MgSiO3, FeSiO3, MgO, FeO indecies */
    iMgSiO3 = -1, iFeSiO3 = -1, iMgO = -1, iFeO = -1;
    auto basename = [](const string& s){ return s.substr(0, s.find('(')); };
    for (int k=0; k<_md.getnumofMolecule(); k++){
	string base = basename(_md[k].getMoleculeName());
	if (base == "MgSiO3"){ iMgSiO3 = k; continue;}
	if (base == "FeSiO3"){ iFeSiO3 = k; continue;}
	if (base == "MgO")   { iMgO = k; continue;}
	if (base == "FeO")   { iFeO = k; continue;}
    }    
    
    /* store mass balance matrix */
    massBalance    _mb(_md);
    massm = _mb.get_massBalance().transpose();
    
    /*cout << " massm size: " << massm.nrows() << " , " << massm.mcols() << endl;
      for (int i=0; i<massm.nrows(); i++){
      for (int j=0; j<massm.mcols(); j++){ cout << massm[i][j] << "  "; }
      cout << endl;
      }*/

    // store thermodynamic data
    W0.resize(0.0, 14);
    W0[0]=0.964;     W0[1]=-0.2861;     W0[2]=2.626e+10;   W0[3]=4.1252;
    W0[4]=1.549e-5;  W0[5]= 3.32;       W0[6]=0.055921;    W0[7]=0.23;
    
    W0[8] =-126705;  W0[9]=1.353e-06;   W0[10]=3.44128;
    W0[11]=-99917.;  W0[12]=6.329e-07;  W0[13]=52.9655;    
}
gcell gcell::operator=(const gcell &copy){
    /* copy and assign */
    r        = copy.r;
    T        = copy.T;      P    = copy.P;    dP    = copy.dP;   
    alpha    = copy.alpha;  Cp   = copy.Cp;
    rho      = copy.rho;    rhos = copy.rhos; rhol  = copy.rhol;   
    list_txt = copy.list_txt;
    n_melt   = copy.n_melt;
    n_solid  = copy.n_solid;
    mass_spec= copy.mass_spec;
    massm    = copy.massm;
    m_comp   = copy.m_comp;
    
    return *this;
}
void  gcell::find_pointer(){
    cout << "show pointer" << endl;
    cout << &r << endl;
    cout << &n_melt << endl;
    cout << &n_solid << endl;
    cout << &massm   << "\t" << sizeof(massm)  << endl;
    cout << &m_comp  << "\t" << sizeof(m_comp) << endl;
}
void  gcell::set_list(string _s){
    list_txt = _s;
    m_comp   = (int)n_solid.size();
    
    /* store molar mass of each species */
    MoleculeData_G _md(list_txt,T,P);
    mass_spec.resize(0.0,m_comp);
    for (int i=0; i<m_comp; i++){ mass_spec[i] = _md[i].getWeight();}
    
    /* store mass balance matrix */
    massBalance    _mb(_md);
    massm = _mb.get_massBalance().transpose();
}
double gcell::melt_fraction(){
    /* calc volume fraction of melt
       ... applicable ONLY for the MgO-FeO-SiO2 ternary system */
    MoleculeData_G   slist(list_txt, T, P);
    // massm  = massbo.get_massBalance().transpose();
    
    /* reassure n_melt & n_solid are stored correctly */
    tensor1d<double> ntotl = get_totalC();
    tensor1d<int>    phase = slist.getphase();
    n_melt = 0; n_solid = 0;
    for (int j=0; j<m_comp; j++){
        if (phase[j] == 1){ n_melt[j]  = ntotl[j];}
        else              { n_solid[j] = ntotl[j];}
    }

    double solid_mass = n_solid* mass_spec;
    double melt_mass  = n_melt * mass_spec;
    
    if      (melt_mass == 0){ return 0.; }
    else if(solid_mass == 0){ return 1.; }
    
    double v_mel = melt_mass / rhol;
    double v_sol = solid_mass/ rhos;
    // tensor1d<double> e_mel = massm*n_melt, e_sol = massm*n_solid;
    //cout << "mfrac: " << v_mel << " " << v_sol << " " << e_mel[0] << " " << e_mel[1];
    //cout << " " << e_mel[2] << "/" << e_sol[0] << " " << e_sol[1] << " " << e_sol[2] << endl;
    
    return v_mel/(v_mel+v_sol);
}
void gcell::adjust_zero(tensor1d<double>& n_in){
    double nmax = 0.;
    for (int j=0; j<m_comp; j++){
	if (n_in[j] > nmax){ nmax = n_in[j]; }
    }

    /* eliminate very small value */
    for (int j=0; j<m_comp; j++){
	if (n_in[j] < nmax*DBL_MIN ){ n_in[j] = 0.; }
    }

    /* avoid small melt fraction */
    if (melt_fraction() < 0.0001 and n_in.size() > 4){
	for (int j=m_comp-3; j<m_comp; j++){ n_in[j] = 0; }
    }
}
void gcell::Gibbsmin_CG_rho(){
    /* eliminate negligible mole amounts */
    tensor1d<double>  n_init = n_melt + n_solid;
    adjust_zero(n_init);
    
    /* calculate equilibrium composition in the given T&P composition */
    MoleculeData_G    slist(list_txt, T, P);
    gibbsminCG        res(slist, n_init);
    double            G0 = res.getGbest()*(R*T);
    
    /* store result */
    tensor1d<double> nbest = res.getnbest();
    tensor1d<int>    phase = res.getphase();
    int m_comp = nbest.size();
    if (m_comp != n_melt.size()){
        cout << "ERROR: no. of species not expected! " << m_comp;
        cout << " but, " << n_melt.size() << endl;
        for (int j=0; j<m_comp; j++){
            cout << slist[j].getMoleculeName()<<"\t"<<n_melt[j]<<" -> "<<nbest[j]<<endl;
        }
    }
    
    /* try multiple rounds of calculation to ensure minimum, if necessary
       exist == n_init.size() means all species are present, so not much room for error */
    size_t exist = 0;
    for (size_t j=0; j<n_init.size(); j++){ if (nbest[j]>0){ exist++; } }
    
    double eT = -10,  eP = 1e8;
    if (exist != n_init.size()){
	/* perturb to lower T & higher P to ensure the emergence of low-concentration species  */	
	MoleculeData_G    slist_low(list_txt, T+eT, P+eP);
	gibbsminCG        res_low(slist_low, n_init);

	tensor1d<double> nbest_low = res_low.getnbest();
	
	/* re-run calculation */
	gibbsminCG        res1(slist, nbest_low);
	double            G1 = res1.getGbest()*(R*T);
	// cout << "G comp: " << G0 << "\t" << G1 << "\t G0-G1 = " << G0-G1 << endl;
	
	/* pick the better one */
	if (G1 < G0){
	    nbest = res1.getnbest();
	    phase = res1.getphase();
	    G0 = G1; cout << "+";
	}
    }
    
    n_melt = 0; n_solid = 0;  /* reset composition */
    for (int j=0; j<m_comp; j++){
        if (phase[j] == 1){ n_melt[j]  = nbest[j];}
        else              { n_solid[j] = nbest[j];}
    }
    
    /* extract stable phase information */
    double eps = 1e-10;
    vector<string>   active_species;
    vector<int>      active_idx;
    for (int j=0; j<(int)n_init.size(); j++){
	if (nbest[j] > nbest.max()*eps){
	    /* below solidus at high pressure: exclude liquid species */
	    if (T < Tsol and P > P_upper and phase[j] == 1){ continue; }
	    active_species.push_back(slist[j].getMoleculeName());
	    active_idx.push_back(j);
	}
    }
    
    tensor1d<double> nbest_active(0.0, active_idx.size());
    for (int j=0; j<(int)nbest_active.size(); j++){ nbest_active[j] = nbest[active_idx[j]]; }
    
    /* perturb to get density */
    MoleculeData_G    slistP(active_species, T, P+eP);
    gibbsminCG        resP(slistP, nbest_active);         double GP = resP.getGbest()*(R*T);
    tensor1d<double>  nbestP = resP.getnbest();
    
    double  V0 =  (GP-G0)/eP,  umass = nbest*mass_spec;   rho = umass/V0;

}
tuple<vector<string>, tensor1d<double>> gcell::which_solid_species(tensor1d<double>& n_init){
    vector<string>    list_species;
    tensor1d<double>  n_convert;
    
    if (P > P_upper){
	
	list_species.push_back("MgSiO3(p)");
	list_species.push_back("FeSiO3(p)");
	list_species.push_back("MgO(p)");
	list_species.push_back("FeO(p)");

	if (T > Tsol){
	    list_species.push_back("MgO(l)");
	    list_species.push_back("FeO(l)");
	    list_species.push_back("SiO2(l)");
	    
	    return forward_as_tuple(list_species, n_init);
	}else{
	    n_convert.resize(0.0, list_species.size());
	    for (int j=0; j<(int)n_convert.size(); j++){ n_convert[j] = n_init[j]; }
	    
	    n_convert[0] += n_init[6];
	    n_convert[2] += (n_init[4] - n_init[6]);
	    n_convert[3] += n_init[5];
	    
	    // return forward_as_tuple(list_species, n_convert);
	}

    }
    else{
	// calc the elemental composition of the solid phase
	tensor1d<double> ee = massm * n_solid;

	// if no solid exists (n_solid==0), fall back to using the total
	// composition `n_init` to estimate the stable phases instead, and
	// flag this case with nosolid = true.
	
	bool nosolid = false;
	if (n_solid.sum() == 0 or T < Tsol){ ee = massm * n_init;  nosolid = true; }

	
	// determine the stable (Mg,Fe)2SiO4-(Mg,Fe)SiO3 phase assemblage at pressure P
	// `s1` is a two-letter code: the first letter gives the stable phase of
	// (Mg,Fe)2SiO4 (owp), the second gives the stable phase of
	// (Mg,Fe)SiO3  (op).
	
	string s1;  int stable_phase_found = 0;
	double nFepv0, nFepv1, eps = 1e-10;
	// cout << nosolid << " nosolid? \t" << ee[0] << "\t" << ee[1] << "\t" << ee[2] << "\t" << nFepv0 << endl;
	
	if(P > P_olivine){
	    double E0, E1, tmp;
	    tie(E0, nFepv0, tmp)     = deltamu(ee, T, P);
	    
	    if (nFepv0 == ee[2] or nFepv0 == 0.){
		stable_phase_found = 2;
		nFepv1 = maxv(2*(ee[1]-ee[0])-ee[2], 0.);
	    }else{
		tie(s1, E1, nFepv1, tmp) = deltamu_rnpv(ee, T, P);
		
		if (E1 < E0){ stable_phase_found = 1; }
		else        { stable_phase_found = 2; }
	    }
	}else{
	    // Below P_olivine, olivine/opx are assumed stable by default ("oo")
	    s1 = "oo"; stable_phase_found = 1;
	    nFepv1 = maxv(2*(ee[1]-ee[0])-ee[2], 0.);
	}
	
	
	// create `list_species` based on the search above
	// stable phase information is tored in `s1`
	//
	// stable_phase_found == 1: (Mg,Fe)2SiO4 + (Mg,Fe)SiO3
	// stable_phase_found == 2: (Mg,Fe)SiO3  + (Mg,Fe)O
	
	if(stable_phase_found == 1){
	    list_species.push_back(string("Mg2SiO4(") + s1[0] + ")");
	    list_species.push_back(string("Fe2SiO4(") + s1[0] + ")");
	    list_species.push_back(string("MgSiO3(")  + s1[1] + ")");
	    list_species.push_back(string("FeSiO3(")  + s1[1] + ")");

	    // convert molar amounts from n_solid to n_convert.
	    // if nosolid is true, no solid phase exists, so leave n_convert empty.
	    
	    n_convert.resize(0.0, list_species.size());
	    if (!nosolid or T < Tsol){
		n_convert[0] =  ee[0]+ee[2]*.5-ee[1]+nFepv1*.5; // MgO + MgSiO3 -> Mg2SiO4
		n_convert[1] = (ee[2]-nFepv1)*.5;               // FeO + FeSiO3 -> Fe2SiO4
		n_convert[2] = (ee[0]-2*n_convert[0]);          // remaining MgSiO3
		n_convert[3] = nFepv1;                          // remaining FeSiO3

		// when npv = nFepv = 0, n_convert[2] = nMgpv should be 0 as well
		// avoid rounding error to cause negative n_convert[2]
		if (nFepv1 == 0 and n_convert[2] < n_convert[0]*eps){ n_convert[2] = 0; }
	    }
	    else if (nosolid and T > Tsol){}  // do nothing, add n_melt with `add_liquid_species`
	    
	    // if numerical error is causing n_Fe2SiO4 < 0...
	    if (n_convert[1] < 0){
		double nol = ee[0]+ee[2]-ee[1], npv = -ee[0]+2*ee[1]-ee[2];
		cout << "gcell.cpp - solid_species: Numerical error. nol < 0" << endl;
		
		n_convert = 0.;
		if (nol < npv*eps ){ n_convert[2] = ee[0];  n_convert[3] = ee[2]; }
		else               { cout << "BOO!" << endl; exit(2); }
	    }
	    
	    // if for some reason, n_MgSiO3 < 0...
	    if (n_convert[2] < 0 or n_convert[3] < 0){
		cout << "n_convert < 0: nFepv = " << scientific << nFepv1 << "\t" << fixed << P/1e9 << " GPa" << endl;
		cout << "gcell.cpp - solid_species: Conversion failed. Not enough MgO/FeO" << endl;
		for (int j=0; j<7; j++){ cout << n_init[j] << "\t"; }  cout << endl;
		
		/* assign MgO(p) and FeO(p) into melt phase */
		n_convert = 0;
		n_convert[2] = n_init[0];
		n_convert[3] = n_init[1];
		n_init[4]   += n_init[2];  n_init[2] = 0;
		n_init[5]   += n_init[3];  n_init[3] = 0;
	    }
	    
	}else if(stable_phase_found == 2){
	    
	    list_species.push_back("MgSiO3(p)");
	    list_species.push_back("FeSiO3(p)");
	    list_species.push_back("MgO(p)");
	    list_species.push_back("FeO(p)");

	    n_convert.resize(0.0, list_species.size());
	    
	    if (!nosolid or T < Tsol){
		n_convert[0] = ee[1]-nFepv0;                  // MgSiO3
		n_convert[1] = nFepv0;                        // FeSiO3
		n_convert[2] = ee[0]-ee[1]+nFepv0;            // MgO(p)
		n_convert[3] = ee[2]-nFepv0;                  // FeO(p)

		// for (int k=0; k<(int)list_species.size(); k++){ cout << list_species[k] << "\t" << n_convert[k] << endl; }		
	    }

	    if (n_convert[0] < 0){ // if for some reason, n_convert was negative, adjust results
		ofstream fout("./record3.txt", ios::app);
		fout << P/1e9 << " GPa. n_convert neg: " << n_init[0] << "\t" << n_init[1] << "\t" << n_init[2] << "\t" << n_init[3] << "\t" << n_init[4] << "\t" << n_init[5] << "\t" << n_init[6] << "\t nFepv0 " << nFepv0 << endl;
		    
		double neg = -n_convert[0]*1.01;
		n_convert[0] += neg;
		n_init[4]    -= neg;
		n_init[6]    -= neg;

		exit(2);
	    }
	    
	}else{
	    /* compare chemical potential of olivine vs wadsleyite vs ringwoodite to select stable polymorph */
	    Molecule_Gibbs m_Mgol("Mg2SiO4(o)", T, P);  double G_Mgol = m_Mgol.getGibbsE();
	    Molecule_Gibbs m_Mgwd("Mg2SiO4(w)", T, P);  double G_Mgwd = m_Mgwd.getGibbsE();
	    Molecule_Gibbs m_Mgrn("Mg2SiO4(r)", T, P);  double G_Mgrn = m_Mgrn.getGibbsE();
	    Molecule_Gibbs m_Feol("Fe2SiO4(o)", T, P);  double G_Feol = m_Feol.getGibbsE();
	    Molecule_Gibbs m_Fewd("Fe2SiO4(w)", T, P);  double G_Fewd = m_Fewd.getGibbsE();
	    Molecule_Gibbs m_Fern("Fe2SiO4(r)", T, P);  double G_Fern = m_Fern.getGibbsE();
	    
	    /* determine the minimum-G (stable) phase for each end-member */
	    enum Polymorph { OLIVINE, WADSLEYITE, RINGWOODITE };
	    
	    auto stablePhase = [](double G_ol, double G_wd, double G_rn) -> Polymorph {
		if (G_ol <= G_wd && G_ol <= G_rn) return OLIVINE;
		if (G_wd <= G_ol && G_wd <= G_rn) return WADSLEYITE;
		return RINGWOODITE;
	    };
	    
	    Polymorph Mg_phase = stablePhase(G_Mgol, G_Mgwd, G_Mgrn);
	    Polymorph Fe_phase = stablePhase(G_Feol, G_Fewd, G_Fern);
	    
	    // cout << "Mg: " << G_Mgol << "\t" << G_Mgwd << "\t" << G_Mgrn << endl;
	    // cout << "Fe: " << G_Feol << "\t" << G_Fewd << "\t" << G_Fern << endl;

	    /* include every phase implicated by either cation, so the solid-solution
	       equilibrium calc has all relevant endmembers available */
	    bool need_ol = (Mg_phase==OLIVINE    || Fe_phase==OLIVINE);
	    bool need_wd = (Mg_phase==WADSLEYITE || Fe_phase==WADSLEYITE);
	    bool need_rn = (Mg_phase==RINGWOODITE|| Fe_phase==RINGWOODITE);

	    if (need_ol){ list_species.push_back("Mg2SiO4(o)"); list_species.push_back("Fe2SiO4(o)"); }
	    if (need_wd){ list_species.push_back("Mg2SiO4(w)"); list_species.push_back("Fe2SiO4(w)"); }
	    if (need_rn){ list_species.push_back("Mg2SiO4(r)"); list_species.push_back("Fe2SiO4(r)"); }
	    
	    /* compare chemical potential of pyroxene vs bridgmanite to select stable polymorph */
	    Molecule_Gibbs m_Mgpx("MgSiO3(o)", T, P);  double G_Mgpx = m_Mgpx.getGibbsE();
	    Molecule_Gibbs m_Mgpv("MgSiO3(p)", T, P);  double G_Mgpv = m_Mgpv.getGibbsE();
	    Molecule_Gibbs m_Fepx("FeSiO3(o)", T, P);  double G_Fepx = m_Fepx.getGibbsE();
	    Molecule_Gibbs m_Fepv("FeSiO3(p)", T, P);  double G_Fepv = m_Fepv.getGibbsE();
	    
	    if (G_Mgpx < G_Mgpv and G_Fepx < G_Fepv){
		list_species.push_back("MgSiO3(o)");    list_species.push_back("FeSiO3(o)");}
	    else if (G_Mgpx > G_Mgpv and G_Fepx > G_Fepv){
		list_species.push_back("MgSiO3(p)");    list_species.push_back("FeSiO3(p)");}
	    else{
		list_species.push_back("MgSiO3(o)");    list_species.push_back("FeSiO3(o)");
		list_species.push_back("MgSiO3(p)");    list_species.push_back("FeSiO3(p)");
	    }

	    /* add ferropericlase */
	    list_species.push_back("MgO(p)");        list_species.push_back("FeO(p)");
	    
	    
	    /* convert n_init {MgSiO3, FeSiO3, MgO, FeO} to n_convert indexed by list_species */
	    n_convert.resize(0.0, list_species.size());
	    MoleculeData_G  slist_init(list_txt, T, P);
	    
	    auto basename = [](const string& s){ return s.substr(0, s.find('(')); };
	    for (int j=0; j<slist_init.getnumofMolecule()-3; j++){ // -3 to account for last 3 melt species
		string s_init = slist_init[j].getMoleculeName();
		string b_init = basename(s_init);
		
		for (int k=0; k<(int)list_species.size(); k++){
		    string base = basename(list_species[k]);
		    if (base == b_init){ n_convert[k] += n_init[j]; break;}
		}
	    }
	    	    
	    /* if n_solid == 0, seed from melt composition to avoid zero starting vector 

	       distribute melt Si proportionally between Mg and Fe bridgmanites,
	       remainder goes to MgO & FeO                                              

	       note that, allocation depends on the order of list_species.push_back()
	       potential cause for error                                                  */
	    
	    bool nosolid = 0;
	    if (n_convert.sum() == 0){
		
		nosolid = true;
		// for (int j=0; j<(int)n_init.size(); j++){ cout << n_init[j] << "\t"; }
		// cout << "@ " << T << " K in mid-mantle. Tsol = " << Tsol << endl;
		
		int mcomp_conv = n_convert.size();
		
		n_convert[mcomp_conv-4] = n_melt[6] * n_melt[4] / (n_melt[4] + n_melt[5]);  // MgSiO3
		n_convert[mcomp_conv-3] = n_melt[6] * n_melt[5] / (n_melt[4] + n_melt[5]);  // FeSiO3
		n_convert[mcomp_conv-2] = n_melt[4] - n_convert[mcomp_conv-4];              // MgO
		n_convert[mcomp_conv-1] = n_melt[5] - n_convert[mcomp_conv-3];              // FeO
	    }
	    

	    /* check with species are stable under this T, P conditions */
	    MoleculeData_G    slist(list_species, T, P);
	    gibbsminCG        res(slist, n_convert);
	    tensor1d<double>  nbest = res.getnbest();

	    /* extract mole amounts for active species only */
	    vector<string>   active_species;
	    vector<int>      active_idx;
	    double           eps = 1e-10;
	    for (int j=0; j<(int)n_convert.size(); j++){
		if (nbest[j] > eps){
		    cout << slist[j].getMoleculeName() << "\t";
		    active_species.push_back(slist[j].getMoleculeName());
		    active_idx.push_back(j);
		}
	    }

	    if (active_idx.size()==4 and
		find(active_species.begin(), active_species.end(), "Mg2SiO4(r)") != active_species.end() and
		find(active_species.begin(), active_species.end(), "MgO(p)")     != active_species.end()){
		
		ofstream fout("./record.txt", ios::app);
		fout << "Ringwoodite and MgO(p) coexisting... Any problem?" << endl;
	    }
	    
	    tensor1d<double> nbest_active(0.0, active_idx.size());
	    for (int j=0; j<(int)nbest_active.size(); j++){ nbest_active[j] = nbest[active_idx[j]]; }
	    
	    /*
	    cout << "nbest_active.size()=" << nbest_active.size() 
		 << " active_idx.size()=" << active_idx.size()
		 << " slist.size()=" << slist.getnumofMolecule() << endl;
	    cout << "reduced " << P/1e9 << " , " << T << endl;
	    for (int j=0; j<nbest_active.size(); j++){
		cout << slist[active_idx[j]].getMoleculeName() << "\t" << nbest_active[j] << endl;
	    }
	    for (int j=0; j<n_init.size(); j++){ cout << n_init[j] << "\t"; } cout << endl;
	    */
	    
	    /* when nosolid == True, n_melt was used to determine stable solid minerals.
	     n_melt is going to be added back in add_liquid_species, so nbest_active should be erased. */
	    if (nosolid){ nbest_active = 0; }
	    
	    list_species = active_species;
	    n_convert = nbest_active;
	}
	
	// append liquid species to the stable solid assemblage
        if (T > Tsol){ add_liquid_species(list_species, n_convert, n_init);  }
	
	// for (int k=0; k<(int)list_species.size(); k++){ cout << list_species[k] << "\t" << n_convert[k] << endl; }
    }
    
    return forward_as_tuple(list_species, n_convert);
}
void gcell::add_liquid_species(vector<string>& solid_species, tensor1d<double>& n_conv, tensor1d<double>& n_init){
    /*
      Adds liquid species to the stable solid assemblage.
      expands n_convert by 3 to accommodate moles of MgO(l), FeO(l), and SiO2(l) 
    */
    int m_conv = n_conv.size(), m_comp = n_melt.size();
    n_conv.resize(0.0, m_conv+3);
    
    solid_species.push_back("MgO(l)");   n_conv[m_conv]   = n_init[m_comp-3];
    solid_species.push_back("FeO(l)");   n_conv[m_conv+1] = n_init[m_comp-2];
    solid_species.push_back("SiO2(l)");  n_conv[m_conv+2] = n_init[m_comp-1];
}
tensor1d<double> gcell::restore_org_composition(tensor1d<double>& n_in, vector<string>& list_species){
    /* 
       This function restores the original bulk composition (set in main.cpp, stored in list_txt)
       from the species-space representation produced by which_solid_species 
       
       if P > P_upper, which_solid_species made no changes — return n_in unchanged 
    */
    if (P > P_upper and T > Tsol){ return n_in; }
    
    /* if P < P_upper, store the restored result in n_rewrite */
    tensor1d<double>  n_rewrite(0.0, n_melt.size());
    
    /* get species information - for the equilibrium composition */
    MoleculeData_G   slist(list_species, T, P);
    massBalance      massbo(slist);
    Matrix<double>   massmx = massbo.get_massBalance();
    
    /* convert solid composition to {MgSiO3, FeSiO3, MgO, FeO} basis
       Mg2SiO4 -> MgSiO3 + MgO
       Fe2SiO4 -> FeSiO3 + FeO
       ... */
    int m_in  = (int)list_species.size();
    int jsave = m_in;
    for (int j=0; j<m_in; j++){
	if (list_species[j] == "MgO(l)"){ jsave = j; break; }
	if      (massmx[j][0] == 2 and massmx[j][1] == 1){ n_rewrite[0] += n_in[j];  n_rewrite[2] += n_in[j]; }  // Mg2SiO4
	else if (massmx[j][2] == 2 and massmx[j][1] == 1){ n_rewrite[1] += n_in[j];  n_rewrite[3] += n_in[j]; }  // Fe2SiO4
	else if (massmx[j][0] == 1 and massmx[j][1] == 1){ n_rewrite[0] += n_in[j];                           }  // MgSiO3
	else if (massmx[j][2] == 1 and massmx[j][1] == 1){ n_rewrite[1] += n_in[j];                           }  // FeSiO3
	else if (massmx[j][0] == 1 and massmx[j][1] == 0){ n_rewrite[2] += n_in[j];                           }  // MgO
	else if (massmx[j][2] == 1 and massmx[j][1] == 0){ n_rewrite[3] += n_in[j];                           }  // FeO	
    }
    
    /* the final 3 entries are MgO(l), FeO(l), SiO2(l), so copy directly */
    if (P < P_upper or T > Tsol){
	int m_comp = n_melt.size(), jt=0;
	// for (int j=0; j<m_comp; j++){ cout << n_rewrite[j] << "\t"; } cout << " , " << endl;
	// for (int j=0; j<m_in;   j++){ cout << n_in[j] << "\t"; } cout << " ,, " << endl;
	
	// cout << jsave << " v.s." << m_in << endl;
	for (int j=jsave; j<m_in; j++){
	    n_rewrite[m_comp-3+jt] = n_in[j];
	    jt++;
	}
	
    }
    
    return n_rewrite;
}
void gcell::Gibbsmin_CG(int mode){
    double mf_small = 1e-5;
    
    chrono::high_resolution_clock::time_point t1 = chrono::high_resolution_clock::now();
    
    /* eliminate negligible mole amounts */
    tensor1d<double>  n_init = n_melt + n_solid;
    adjust_zero(n_init);
    
    /* mode = 1 is used in calc_Trheo, which only needs equilibrium composition (no alpha, Cp, etc.)
       ... b/c we search for range of temperature, composition is reset before performing minimization */
    if (mode == 1 and n_solid.sum()==0){
	MoleculeData_G    slist_init(list_txt, T, P);
	massBalance       massbo_init(slist_init);
	tensor1d<double>  el    = massm * n_init;
	
	tensor1d<double>  atom = massbo_init.get_atomic();
	auto basename = [](const string& s){ return s.substr(0, s.find('(')); };
	

	double nMgO, nFeO, nSiO2;
	for (int k=0; k<(int)el.size(); k++){
	    if      (int(atom[k]) == 12){ nMgO = el[k]; }
	    else if (int(atom[k]) == 26){ nFeO = el[k]; }
	    else if (int(atom[k]) == 14){ nSiO2= el[k]; }
	}
	n_init = 0;  // reset n_init and re-store to the solid part
	bool dMgSiO3=false, dFeSiO3=false, dMgO=false, dFeO=false;
	for (int j=0; j<slist_init.getnumofMolecule(); j++){
	    string base = basename(slist_init[j].getMoleculeName());
	    if      (base == "MgSiO3" and !dMgSiO3){ n_init[j] = nSiO2 * nMgO / (nMgO + nFeO);         dMgSiO3 = true; }
	    else if (base == "FeSiO3" and !dFeSiO3){ n_init[j] = nSiO2 * nFeO / (nMgO + nFeO);         dFeSiO3 = true; }
	    else if (base == "MgO"    and !dMgO)   { n_init[j] = nMgO  - nSiO2 * nMgO / (nMgO + nFeO); dMgO    = true; }
	    else if (base == "FeO"    and !dFeO)   { n_init[j] = nFeO  - nSiO2 * nFeO / (nMgO + nFeO); dFeO    = true; }
	}

	// store in n_solid and reset n_melt
	n_solid = n_init;  n_melt = 0;
	
	// for (int j=0; j<n_init.size(); j++){ cout << n_init[j] << "\t"; } cout << " .. " << endl;
    }

    tensor1d<double> save;
    if (P < P_upper or T < Tsol or 1){ // checking purpose
	tensor1d<double> ee = massm * n_init;
	save = ee;
	
	// if (P < 12e9){ for (int j=0; j<ee.size(); j++){ cout << ee[j] << "\t"; } cout << " ? " << endl; }
	// for (int j=0; j<n_init.size(); j++){ cout << n_init[j] << "\t"; } cout << " .. " << endl;
    }

    
    /* Step 1: choose stable solid phases for P, T 
       
       - CG_species: list of species stable under these conditions
       - n_conv    : molar amounts satisfying mass balance with n_init
     */
    vector<string> CG_species;   tensor1d<double> n_conv;
    tie(CG_species, n_conv) = which_solid_species(n_init);
    // for (int k=0; k<(int)CG_species.size(); k++){ cout << CG_species[k] << "\t" << n_conv[k] << endl; }		
    
    /* Step 2: calc equilibrium compositions */
    MoleculeData_G    slist(CG_species, T, P);
    gibbsminCG        res(slist, n_conv);
    double            G0    = res.getGbest()*(R*T);
    tensor1d<double>  nbest = res.getnbest();
    
    /* Step 2-2: try multiple rounds of calculation to ensure minimum, if necessary
       exist == n_init.size() means all species are present, so not much room for error 
    */
    size_t exist = 0;
    for (size_t j=0; j<n_conv.size(); j++){ if (nbest[j]>0){ exist++; } }
    
    if (exist != n_conv.size()){
	/* perturb to lower T & higher P to ensure small molecules are also present  */
	double eT = -10,  eP = 1e8;
	if (melt_fraction() < mf_small){ eT = 1;  eP = -1e8; }
	
	MoleculeData_G    slist_low(CG_species, T+eT, P+eP);
	gibbsminCG        res_low(slist_low, n_conv);

	tensor1d<double>  nbest_low = res_low.getnbest();
	
	/* re-run calculation */
	gibbsminCG        res1(slist, nbest_low);
	double            G1 = res1.getGbest()*(R*T);
	// cout << "G comp: " << G0 << "\t" << G1 << "\t G0-G1 = " << G0-G1 << endl;
	
	/* pick the better one */
	if (G1 < G0){
	    nbest = res1.getnbest();  G0 = G1;
	    if (eT < 0){ cout << "+"; }
	    else       { cout << "-"; }
	}
    }
    
    /* stop here if adiabat is not necessary */
    if (mode == 1){
	nbest = restore_org_composition(nbest, CG_species);
	// if (melt_fraction() < 0.405 and melt_fraction() > 0.395) cout << "oo: " << CG_species[0] << "\t" << CG_species[2] << endl;
	
	// store nbest to n_melt/n_solid
	n_melt = 0; n_solid = 0;
	for (int j=0; j<m_comp; j++){
	    if (j>m_comp-4)   { n_melt[j]  = nbest[j];}
	    else              { n_solid[j] = nbest[j];}
	}
	
	// check results
	tensor1d<double> ee = massm * nbest;
	for (int j=0; j<ee.size(); j++){
	    if (abs(save[j] - ee[j]) > 0.1){
		cout << "ERROR!!!! check save" << endl;		
		cout << save[0] << " \t -> " << ee[0] << endl;
		cout << save[1] << " \t -> " << ee[1] << endl;
		cout << save[2] << " \t -> " << ee[2] << endl;

		for (int j=0; j<nbest.size(); j++){ cout << n_init[j] << "\t"; } cout << " -> " << endl;
		for (int j=0; j<nbest.size(); j++){ cout << nbest[j] << "\t"; } cout << " , " << endl;
		cout << T << "\t Tsol = " << Tsol << "\t" << P/1e9 << " GPa" << endl;
		exit(2);
	    }
	}	
	
	// chrono::high_resolution_clock::time_point t2 = chrono::high_resolution_clock::now();
	// cout << P/1e9 << " GPa, \t T = " << T << " K.\t Tsol = " << Tsol << "\t t1= " << chrono::duration<double,std::milli>(t2-t1).count()  << endl;
	return;
    }

    /* extract stable phase information */
    double eps = 1e-10;
    vector<string>   active_species;
    vector<int>      active_idx;
    for (int j=0; j<(int)n_conv.size(); j++){
	// if (abs(melt_fraction() - 0.4) < 0.01){ cout << slist[j].getMoleculeName() << "\t" << nbest[j];
	// if (j==0) cout << "\t" << P/1e9 << "\t" << T << " K"; 
	//  cout << endl;
	// }
	if (nbest[j] > nbest.max()*eps){
	    active_species.push_back(slist[j].getMoleculeName());
	    active_idx.push_back(j);
	}
    }
    
    tensor1d<double> nbest_active(0.0, active_idx.size());
    for (int j=0; j<(int)nbest_active.size(); j++){ nbest_active[j] = nbest[active_idx[j]]; }
    
    /* perturb to calc alpha, rho, and Cp */
    double eT = -1, eP = 1e7;
    if (melt_fraction() < mf_small and melt_fraction() > 0){ eT = 1;  eP = -1e7; }
    
    MoleculeData_G    slistP(active_species, T, P+eP);
    gibbsminCG        resP(slistP, nbest_active);         double GP = resP.getGbest()*(R*T);
    tensor1d<double>  nbestP = resP.getnbest();
        
    MoleculeData_G    slistT(active_species, T+eT, P);
    gibbsminCG        resT(slistT, nbest_active);         double GT = resT.getGbest()*(R*(T+eT));
    tensor1d<double>  nbestT = resT.getnbest();
    
    MoleculeData_G    slistTT(active_species, T+2*eT, P);
    gibbsminCG        resTT(slistTT, nbest_active);       double GTT= resTT.getGbest()*(R*(T+2*eT));
    tensor1d<double>  nbestTT = resTT.getnbest();
        
    MoleculeData_G    slistTP(active_species, T+eT, P+eP);
    gibbsminCG        resTP(slistTP, nbest_active);       double GTP= resTP.getGbest()*(R*(T+eT));
    tensor1d<double>  nbestTP = resTP.getnbest();
    
    bool isT  = issame_equili_species(nbest_active, nbestT);
    bool isTT = issame_equili_species(nbest_active, nbestTT);
    bool isP  = issame_equili_species(nbest_active, nbestP);
    bool isTP = issame_equili_species(nbest_active, nbestTP);

    nbest = restore_org_composition(nbest, CG_species);
    // for (int j=0; j<nbest.size(); j++){ cout << nbest[j] << "\t"; } cout << " , " << endl;
    
    /* store result */
    int m_comp = nbest.size();
    if (m_comp != n_melt.size()){
        cout << "ERROR: no. of species not expected! " << m_comp;
        cout << " but, " << n_melt.size() << endl;
        for (int j=0; j<m_comp; j++){
            cout << slist[j].getMoleculeName()<<"\t"<<n_melt[j]<<" -> "<<nbest[j]<<endl;
        }
    }
    n_melt = 0; n_solid = 0;  /* reset composition */
    tensor1d<int>    phase(0.0, nbest.size());
    for (int j=0; j<m_comp; j++){
	if (j>m_comp-4)   { phase[j] = 1;         }
        if (phase[j] == 1){ n_melt[j]  = nbest[j];}
        else              { n_solid[j] = nbest[j];}
    }
    
    double  V0 =  (GP-G0)/eP;
    double  VT = (GTP-GT)/eP;
    double  S0 = -(GT-G0)/eT,  ST = -(GTT-GT)/eT,  umass = nbest*mass_spec;
    alpha = (VT-V0)/(eT*(V0+VT)*.5);   rho = umass/V0;   Cp = T*(ST-S0)/(eT*umass);
    
    double mfT = resT.melt_vfrac(), mf0 = res.melt_vfrac();
    dphidT = (mfT - mf0)/eT;
    
    if (rhos==0){ rhos = rho; rhol = rho; }

    if (isT==false or isTT==false or isP==false or isTP==false){
	cout << endl << "mf = " << melt_fraction() << endl;
	cout << T << " K, " << P/1e9 << " GPa - CG eT = " << eT << endl;
	for (int j=0; j<(int)nbestT.size(); j++){ cout << nbest_active[j] << "\t" << nbestT[j] << "\t" << nbestTT[j] << endl; }
	cout << T << "\t" << P/1e9 << " GPa \t" << melt_fraction() << "\t" << alpha << "\t" << Cp << "\t" << rho << "\t ->" << (umass/VT) << endl;
	cout << res.getdn().norm() << "\t" << resT.getdn().norm() << "\t" << resTT.getdn().norm() << endl;
	// exit(2);
    }
    
    if (P < 12e9 or 1){ // P_upper){
	tensor1d<double> ee = massm * nbest;
	// cout << P/1e9 << "\t" << T << "\t" << save[0] << "\t" << n_init[0] << "\t" << n_init[4] << endl;
	for (int j=0; j<ee.size(); j++){
	    if (abs(save[j] - ee[j]) > 0.001){
		cout << "ERROR!!!! check save" << endl;		
		cout << save[0] << " \t -> " << ee[0] << endl;
		cout << save[1] << " \t -> " << ee[1] << endl;
		cout << save[2] << " \t -> " << ee[2] << endl;
		exit(2);
	    }
	}
	// for (int j=0; j<ee.size(); j++){ cout << ee[j] << "\t"; } cout << " ! " << endl;
    }
    
    // chrono::high_resolution_clock::time_point t2 = chrono::high_resolution_clock::now();
    // cout << P/1e9 << " GPa, \t T = " << T << " K.\t Tsol = " << Tsol << "\t t2= " << chrono::duration<double,std::milli>(t2-t1).count()  << endl;
    // cout << P/1e9 << "\t" << T << "\t" << nbest[0] << "\t" << nbest[1] << "\t" << nbest[2] << "\t" << nbest[3] << "\t" << nbest[4] << endl;
} // Gibbmsmin_CG() end
bool gcell::issame_equili_species(tensor1d<double>& n0, tensor1d<double>& n1){
    /* check the sizes of two arrays first */
    if (n0.size() != n1.size()){
	cout << "gcell:issame - array sizes don't match" << endl;
    }
    
    bool issame = 1;
    for (int j=0; j<(int)n0.size(); j++){
	if (n0[j]*n1[j]==0 and (n0[j]>0 or n1[j]>0)){ issame = 0;
	    // cout << j << " -- " << n0[j] << "\t" << n1[j] << "\t";
	    break;
	}
    }

    return issame;
}
double gcell::adiabat(){
    /* return adiabat gradient (al*T)/(rho*Cp) */
    if (alpha < 0 or alpha > 1e-3 or Cp < 0 or rho < 0 or dphidT < 0){
	cout << "racalc: " << alpha << "\t" << Cp << "\t" << rho << "\t" << dphidT << endl;
        double dT = recalc_adiabat(1.);	
    }
    
    return (alpha*T)/(rho*Cp);
}
double gcell::recalc_adiabat(double plus){
    cout << "$";
    double pert  =  plus*((double)rand()/RAND_MAX*2 - 1.0);  // CHANGE -1.0 -> 0.0
    double pertP = -plus*((double)rand()/RAND_MAX*2 - 0)*1e8;
    double eT = 1 + 0.1*(double)rand()/RAND_MAX,  eP = -1e7 + 1e5*(double)rand()/RAND_MAX;
    tensor1d<double> n_init = n_melt + n_solid;
    // cout << "eT = " << eT<< " @" << T+pert << "K, P=" << (P+pertP)/1e9 << endl;
    
    MoleculeData_G    slist(list_txt, T+pert, P+pertP);
    gibbsminCG        res(slist, n_init);
    tensor1d<double>  nbest = res.getnbest();
    tensor1d<int>     phase = res.getphase();
    double            G0 = res.getGbest()*(R*(T+pert));

    /* extract stable phase information */
    double eps = 1e-10;
    vector<string>   active_species;
    vector<int>      active_idx;
    for (int j=0; j<(int)nbest.size(); j++){
	if (nbest[j] > eps){
	    active_species.push_back(slist[j].getMoleculeName());
	    active_idx.push_back(j);
	}
    }
    
    tensor1d<double> nbest_active(0.0, active_idx.size());
    for (int j=0; j<(int)nbest_active.size(); j++){ nbest_active[j] = nbest[active_idx[j]]; }
    
    MoleculeData_G    slistP(active_species, T+pert, P+pertP+eP);
    gibbsminCG        resP(slistP, nbest_active);    double GP = resP.getGbest()*(R*(T+pert));
    tensor1d<double>  nP = resP.getnbest();
    
    MoleculeData_G    slistT(active_species, T+pert+eT, P+pertP);
    gibbsminCG        resT(slistT, nbest_active);    double GT = resT.getGbest()*(R*(T+pert+eT));
    tensor1d<double>  nT = resT.getnbest();
    
    MoleculeData_G    slistTP(active_species, T+pert+eT, P+pertP+eP);
    gibbsminCG        resTP(slistTP, nbest_active);  double GTP = resTP.getGbest()*(R*(T+pert+eT));
    tensor1d<double>  nTP = resTP.getnbest();
    
    MoleculeData_G    slistTT(active_species, T+pert+2*eT, P+pertP);
    gibbsminCG        resTT(slistTT, nbest_active);  double GTT = resTT.getGbest()*(R*(T+pert+2*eT));
    tensor1d<double>  nTT = resTT.getnbest();
    
    double  V0 =  (GP-G0)/eP,  VT =  (GTP-GT)/eP,  umass = nbest*mass_spec;
    double  S0 = -(GT-G0)/eT,  ST = -(GTT-GT)/eT;
    alpha = (VT-V0)/(eT*V0);   Cp = T*(ST-S0)/(eT*umass);   rho = umass/V0;

    double mfT = resT.melt_vfrac(), mf0 = res.melt_vfrac();
    dphidT = (mfT - mf0)/eT;

    // cout << "\t S0: " << S0 << "\t ST: " << ST << endl;
    // cout << "++  alpha = " << alpha << " , Cp = " << Cp << " ,rho = " << rho << "\t T= " << T << "\t" << P/1e9 << " GPa. " << int(plus) << endl;
    
    /*
    cout << "grid com: " << endl;
    for (int j=0; j<(int)nbest.size(); j++){ cout << nbest[j]<<"\t"<<nP[j]<<"\t"<<nT[j]<<"\t"<<nTP[j]<<"\t"<<nTT[j]<<endl; }
    */
    
    if ((alpha < 0 or Cp < 0 or rho < 0) and plus < 3){ plus++; return recalc_adiabat(plus); }
    else  {
	// cout << "res:" << (alpha*T)/(rho*Cp) << endl;
	if (plus > 2.5){
	    alpha = 2e-5;
	    Cp    = 2000;
	    rho   = 4000;
	}
	return (alpha*T)/(rho*Cp);
    }
}
void gcell::set_Tsolidus(){
    
    // the melt model is tuned for the lower mantle; so
    // `set_Tsolidus()` calculation does not convert at low pressure
    // Below 10 GPa, skip the calculation and set `Tsol` to zero.
    if (P < 10e9){ Tsol = 0.;  return; }
    
    
    // elemental composition of this cell
    tensor1d<double>  nin = n_solid + n_melt;
    tensor1d<double>  q = massm * nin;
    
    /* in this function, melting T is determined using the bisection search. 
       ... however, there is some chance of muA = deltamu() being NAN. 
       ... in such a case, we rerun the bisection search for total of `MAX` times. */
    int count = 0, MAX = 5;
    double T0, T1, mu0, mu1, muA = 1, eps = 1e-2, E, nFepv;
    
    while (std::isnan(muA) || (abs(muA) > eps)){
        count++;
        if (count == MAX){ break; }
        
        T0 = 300;   tie(E, nFepv, mu0) = deltamu(q,T0,P);
        T1 = 5100;  tie(E, nFepv, mu1) = deltamu(q,T1,P);
	
	if (mu0 * mu1 > 0){ T0 = 5100; break; }

        /* bisection search */
        while (abs(T1-T0) > 0.0001){
            double TA = (T0+T1)/2.0;
            tie(E,nFepv,muA) = deltamu(q,TA,P);
	    
            if (std::isnan(muA)){ T0 += 1.0; }
            else if(mu0*muA < 0){ T1 = TA;   mu1 = muA; }
            else                { T0 = TA;   mu0 = muA; }
        }
    }
    
    if (T0 > 5099){ Tsol = 0.; }  // reset to 0 if the search failed
    else          { Tsol = (T0+T1)/2; }

    // solve for Tsolidus under a transition zone condiiton
    // ... this assumes     
    if (P > P_upper) return; 

    string pair;  int T0_init, T1_init;
    muA = 1;  count = 0;
    while (std::isnan(muA) || (abs(muA) > eps)){
	count++;
	if (count == MAX){ break; }

	T0_init = 1000 + count*100;
	T1_init = 4000 - count*100;
	
	T0 = T0_init;  tie(pair, E, nFepv, mu0) = deltamu_rnpv(q,T0,P);
	T1 = T1_init;  tie(pair, E, nFepv, mu1) = deltamu_rnpv(q,T1,P);
	
	if (mu0 * mu1 > 0){ cout << "mu: " << mu0 << "\t" << mu1 << endl; continue; }
	
	/* bisection search */
	while (abs(T1-T0) > 0.001){
	    double TA = (T0+T1)/2.0;
	    tie(pair, E, nFepv, muA) = deltamu_rnpv(q,TA,P);
	    
	    if (std::isnan(muA)){ T0 += 1.0; }
	    else if(mu0*muA < 0){ T1 = TA;   mu1 = muA; }
	    else                { T0 = TA;   mu0 = muA; }
	}
    }
    if (T0 > T1_init-1 or T0 < T0_init+1){ T0 = 0; }  // reset to 0 if the search failed
    
    // cout << "Usol = " << Tsol << "\t" << T0  << "\t" << P/1e9 << "\t" << pair << "\t" << E << endl;
    
    if (Tsol < T0){ Tsol = T0; }

}
tuple<double, double, double> gcell::deltamu(const tensor1d<double>& q, const double Ti, const double Pi){
    
    /* chemical potentials */
    tensor1d<double> G1(0.0,1);   G1[0] = W0[0];
    tensor1d<double> G2(0.0,1);   G2[0] = W0[1];
    tensor1d<double> G3(0.0,6);   for (int i=0; i<6; i++){ G3[i] = W0[i+2]; }
    
    Molecule_Gibbs m_MgOl("MgO(l)", Ti,Pi,G1);    double G_MgOl = m_MgOl.getGibbsE();
    Molecule_Gibbs m_FeOl("FeO(l)", Ti,Pi,G2);    double G_FeOl = m_FeOl.getGibbsE();
    Molecule_Gibbs m_SiO2("SiO2(l)",Ti,Pi,G3);    double G_SiO2 = m_SiO2.getGibbsE();
    
    /* mixing parameters */
    tensor1d<double>  Wmix(0.0, 2);
    Wmix[0] =  W0[8]  + W0[9]*Pi - W0[10]*(Ti-1500);   Wmix[1] = W0[11] + W0[12]*Pi - W0[13]*(Ti-1500);
    Wmix /= (R*Ti);
    
    
    Molecule_Gibbs m_Mgpc("MgO(p)",Ti,Pi,G1);     double G_Mgpc = m_Mgpc.getGibbsE();
    Molecule_Gibbs m_Fepc("FeO(p)",Ti,Pi,G1);     double G_Fepc = m_Fepc.getGibbsE();
    Molecule_Gibbs m_Mgpv("MgSiO3(p)",Ti,Pi,G1);  double G_Mgpv = m_Mgpv.getGibbsE();
    Molecule_Gibbs m_Fepv("FeSiO3(p)",Ti,Pi,G1);  double G_Fepv = m_Fepv.getGibbsE();

    // check whether ferropericlase exists
    double npc = q[0]+q[2]-q[1], npv = q[1], eps = 1e-10;
    if (npc < npv*eps){
	// nMgpv = q[0], nFepv = q[2]
	double E = q[0]*(G_Mgpv + log(q[0]/npv)) + q[2]*(G_Fepv + log(q[2]/npv));
	return forward_as_tuple(E, q[2], 0.);
    }else if(npv < npc*eps){
	// nMgpc = q[0], nFepc = q[2]
	double E = q[0]*(G_Mgpc + log(q[0]/npc)) + q[2]*(G_Fepc + log(q[2]/npc));
	return forward_as_tuple(E, 0., 0.);
    }
    
    /* solve for minimization of pv-prc
       ... dmu/dx tracks the change in the GFE of the system.*/
    double dmu = (G_Mgpc - G_Mgpv) - (G_Fepc - G_Fepv);
    
    int count = 0;
    double dx, dmudx;                     // dx = the amount of Fe in perovskite!
    double dx0 = maxv(q[1]-q[0],0.)+eps*maxv(q[0], q[1]); 
    double dmudx0 = dmu + eq_pvprc(dx0,q);
    double dx1 = minv(q[1], q[2])-eps, dmudx1 = dmu + eq_pvprc(dx1,q);
    // cout << "0: " << dmudx0 << " 1: " << dmudx1 << " dx = " << dx0 << endl;
    if (dmudx0 * dmudx1 > 0){ cout << "mcmc.cpp - eq_pvprc. bisec failed."; exit(2); }
    while (abs(dx1-dx0) > eps && count < 1000){
	count++;
	dx    = (dx0+dx1)/2;
	dmudx = dmu + eq_pvprc(dx,q);
        
	if (dmudx*dmudx0 < 0){ dx1 = dx;  dmudx1 = dmudx; }
	else                 { dx0 = dx;  dmudx0 = dmudx; }
    }
        
    tensor1d<double> delact(0.0,3);
    double nMgpc = q[0]+dx-q[1];
    delact[0] = G_Mgpc + log(nMgpc/npc)     - G_MgOl;       // MgO(l) activity
    delact[1] = G_Fepc + log((q[2]-dx)/npc) - G_FeOl;       // FeO(l) activity
    delact[2] = G_Mgpv + log((q[1]-dx)/npv) - (G_Mgpc + log(nMgpc/npc)) - G_SiO2;

    tensor1d<double> r;
    count = 0; bool accept = false;
    while (!accept){
	count++;
	if (count > 500)      { break; }
	else if (count%2 == 1){ tie(r, accept) = Newton(Wmix,delact); }
	else                  { tie(r, accept) = Newton_exp(Wmix,delact); }
    }

    // total Gibbs energy
    double nMgpv = q[1] - dx;
    double E = nMgpc*(G_Mgpc + log(nMgpc/npc)) + (q[2]-dx)   *(G_Fepc + log((q[2]-dx)/npc))
	+      nMgpv*(G_Mgpv + log(nMgpv/npv)) + (q[1]-nMgpv)*(G_Fepv + log((q[1]-nMgpv)/npv));
    
    // cout << r[0] << "  " << r[1] << "  " << r[2] << endl;
    return forward_as_tuple(E, dx, r.sum()-1);     /* left and right shd both be SiO2(l) + actSi at solidus */        
}
double gcell::eq_pvprc(const double dx, const tensor1d<double>& q){
    // double npc  = q[0] +q[2] -q[1], npv  = q[1];
    double nMgO = q[0] -q[1] +dx,   nFeO = q[2]-dx, nMgpv = q[1]-dx, nFepv = dx;
    double dxlogx = log(nMgO/nFeO) + log(nFepv/nMgpv);
    
    if (std::isnan(dxlogx)){
        cout << "dlog_dx = " << log(nMgO/nFeO) << " + " << log(nFepv/nMgpv) << " = " << dxlogx << "\t" << nMgpv << "\t" << nFepv << endl;
        cout << "nMgO? " << nMgO << "\t" << dx << endl;

	tensor1d<double> nt = n_melt + n_solid;
	for (int j=0; j<nt.size(); j++){ cout << scientific << nt[j] << "\t"; } cout << fixed<< P/1e9  << " GPa" << endl;
	cout << T << "\t" << Tsol << "\t q: " << q[0] << "\t" << q[1] << "\t" << q[2] << endl;
	exit(2);
    }
    return dxlogx;
}
double gcell::eq_rnpv(const double dx, const tensor1d<double>& q){
    /* dx = moles of Fe in bridgmanite (nFepv) */
    double nFern = (q[2]-dx)*.5,         nFepv = dx;
    double nMgrn = q[0]+q[2]-q[1]-nFern, nMgpv = q[0]-2*nMgrn;

    // ringwoodite has 2 equivalent cation sites/formula unit,
    // but factor of 2 on its mixing term calncels out/
    double dxlogx = log(nMgrn/nFern) + log(nFepv/nMgpv);

    if (std::isnan(dxlogx)){
        cout << "dlog_dx (ring-brd) = " << dxlogx << endl;
        cout << "nMgrg? " << nMgrn << "  nFerg? " << scientific << nFern << "\t" << nMgpv << "\t" << nFepv << endl;
        tensor1d<double> nt = n_melt + n_solid;
        for (int j=0; j<nt.size(); j++){ cout << fixed << nt[j] << "\t"; } cout << endl;
	cout << "npv = " << -q[0]+2*q[1]-q[2] << endl;
        exit(2);
    }
    return dxlogx;
}

tuple<tensor1d<double>, bool> gcell::Newton(const tensor1d<double>& Wmix, const tensor1d<double>& A){
    /* solve for r(Mg), r(Fe), and r(Si) */
    tensor1d<double>  r(0.0,3), oldr(0.0,3);
    //cout << "del: " << A[0] << "  " << A[1] << "  " << A[2] << endl;
    //cout << "Wmi: " << Wmix[0] << "  " << Wmix[1] << endl;
	
    /* initial guess */
    for (int i=0; i<(int)r.size(); i++){ r[i] = (double)rand()/RAND_MAX; }
    
    int count = 0, MAX = 1e2;
    double absdr = 1, oldabs = 2, eps = 1.0e-10, lim = 1e-10;
    while (absdr > eps && count < MAX && oldabs != absdr){
        
        Matrix<double>   vA(0.0,3,3);
        Vector1d<double> vB(0.0,3);
        
        vA[0][0] = 1/r[0] - Wmix[0]*r[2];
        vA[0][1] =        - Wmix[1]*r[2];
        vA[0][2] =        - Wmix[1]*r[1] + Wmix[0]*(1-r[0]);
        vA[1][0] =        - Wmix[0]*r[2];
        vA[1][1] = 1/r[1] - Wmix[1]*r[2];
        vA[1][2] =        - Wmix[0]*r[0] + Wmix[1]*(1-r[1]);
        vA[2][0] = (1-r[2])*Wmix[0];
        vA[2][1] = (1-r[2])*Wmix[1];
        vA[2][2] = 1/r[2] - Wmix[0]*r[0] - Wmix[1]*r[1];
        
        vB[0] = log(r[0]) + ((1-r[0])*Wmix[0] - r[1]*Wmix[1])*r[2] - A[0];
        vB[1] = log(r[1]) + ((1-r[1])*Wmix[1] - r[0]*Wmix[0])*r[2] - A[1];
        vB[2] = log(r[2]) + (r[0]*Wmix[0] + r[1]*Wmix[1])*(1-r[2]) - A[2];
        vB *= (-1.0);
        
        Matrix<double>    luA = vA.lu_decomp();
        Matrix<double>    inA = luA.lu_inverse();
        tensor1d<double>  dr  = (inA*vB).to_tensor();
        
        oldr = r;        r += dr;
        oldabs = absdr;  absdr = dr.norm();
                
        for (int i=0; i<(int)r.size(); i++){ if (r[i] < 0){ r[i] = lim; }}
        count++;
    }
    
    /* convergence check */
    bool converge = false;
    if (std::isnan(absdr) || r.isnan()){ converge = false; }
    else if (count < MAX || oldabs == absdr || oldr == r){ converge = true; }
    
    return forward_as_tuple(r, converge);
}
tuple<tensor1d<double>, bool> gcell::Newton_exp(const tensor1d<double>& Wmix, const tensor1d<double>& A){
    /* solve for r(Mg), r(Fe), and r(Si)
       ... In Newton_exp, x_Mg = log(r_Mg), r_Mg = exp(x_Mg) is solved.
           the result must be converted using exp at the end of the function. */
    
    /* set initial guess. */
    tensor1d<double>  r(0.0,3);
    for (int i=0; i<(int)r.size(); i++){ r[i] = log((double)rand()/RAND_MAX*1e-7); }
    
    int count = 0, MAX = 1e2;
    double absdr = 1, oldabs = 2, eps = 1.0e-10;
    while (absdr > eps && oldabs != absdr){        
        count++;
        if (count == MAX){ break; }

        Matrix<double>   vA(0.0,3,3);
        Vector1d<double> vB(0.0,3);
        
        vA[0][0] = 1 - Wmix[0]*exp(r[0]+r[2]);
        vA[0][1] =   - Wmix[1]*exp(r[1]+r[2]);
        vA[0][2] =  (- Wmix[1]*exp(r[1]) + Wmix[0]*(1-exp(r[0])))*exp(r[2]);
        vA[1][0] =   - Wmix[0]*exp(r[0]+r[2]);
        vA[1][1] = 1 - Wmix[1]*exp(r[1]+r[2]);
        vA[1][2] =  (- Wmix[0]*exp(r[0]) + Wmix[1]*(1-exp(r[1])))*exp(r[2]);
        vA[2][0] =     Wmix[0]*exp(r[0])*(1-exp(r[2]));
        vA[2][1] =     Wmix[1]*exp(r[1])*(1-exp(r[2]));
        vA[2][2] = 1 -(Wmix[0]*exp(r[0]+r[2]) + Wmix[1]*exp(r[1]+r[2]));
        
        vB[0] = r[0] + ((1-exp(r[0]))*Wmix[0] - exp(r[1])*Wmix[1])*exp(r[2]) - A[0];
        vB[1] = r[1] + ((1-exp(r[1]))*Wmix[1] - exp(r[0])*Wmix[0])*exp(r[2]) - A[1];
        vB[2] = r[2] + (exp(r[0])*Wmix[0] + exp(r[1])*Wmix[1])*(1-exp(r[2])) - A[2];
        vB *= (-1.0);
        
        Matrix<double>    luA = vA.lu_decomp();
        Matrix<double>    inA = luA.lu_inverse();
        tensor1d<double>  dr  = (inA*vB).to_tensor();
        
        r += dr;
        oldabs = absdr;  absdr = dr.norm();
    }
    
    /* check for convergence */
    bool converge = false;
    if (std::isnan(absdr) || r.isnan()){ converge = false; }
    else if (count < MAX || oldabs == absdr){ converge = true; }
    
    /* convert to x_Mg => r_Mg */
    for (int i=0; i<(int)r.size(); i++){ r[i] = exp(r[i]); }
    
    return forward_as_tuple(r, converge);
}


tuple<string, double, double, double> gcell::deltamu_rnpv(const tensor1d<double>& q, const double Ti, const double Pi){
    // same melt-side model from deltamu()
       
    tensor1d<double> G1(0.0,1);   G1[0] = W0[0];
    tensor1d<double> G2(0.0,1);   G2[0] = W0[1];
    tensor1d<double> G3(0.0,6);   for (int i=0; i<6; i++){ G3[i] = W0[i+2]; }

    Molecule_Gibbs m_MgOl("MgO(l)", Ti,Pi,G1);    double G_MgOl = m_MgOl.getGibbsE();
    Molecule_Gibbs m_FeOl("FeO(l)", Ti,Pi,G2);    double G_FeOl = m_FeOl.getGibbsE();
    Molecule_Gibbs m_SiO2("SiO2(l)",Ti,Pi,G3);    double G_SiO2 = m_SiO2.getGibbsE();

    tensor1d<double>  Wmix(0.0, 2);
    Wmix[0] =  W0[8]  + W0[9]*Pi - W0[10]*(Ti-1500);   Wmix[1] = W0[11] + W0[12]*Pi - W0[13]*(Ti-1500);
    Wmix /= (R*Ti);
    
    // solid side: olivine-polymorph + bridgmanite-polymorph
    vector<string> pairs = {"oo", "wo", "ro", "wp", "rp"};
    int    ibest = 0;
    double Ebest = 1e9;
    double nMgol_best, nFeol_best, nMgpv_best, nFepv_best;
    double GMgol_best, GFeol_best, GMgpv_best, GFepv_best;

    // check whether opx/bridgmanite exists
    double nol = q[0]+q[2]-q[1], npv = -q[0]+2*q[1]-q[2], epsx = 1e-10;
    
    for (int i=0; i<5; i++){
	string id = pairs[i];
	
	Molecule_Gibbs m_Mgol(string("Mg2SiO4(")+id[0]+")",Ti,Pi,G1);   double G_Mgol = m_Mgol.getGibbsE();
	Molecule_Gibbs m_Feol(string("Fe2SiO4(")+id[0]+")",Ti,Pi,G1);   double G_Feol = m_Feol.getGibbsE();
	Molecule_Gibbs m_Mgpv(string("MgSiO3(" )+id[1]+")",Ti,Pi,G1);   double G_Mgpv = m_Mgpv.getGibbsE();
	Molecule_Gibbs m_Fepv(string("FeSiO3(" )+id[1]+")",Ti,Pi,G1);   double G_Fepv = m_Fepv.getGibbsE();
	
	/* exchange written per one divalent cation, so it lines up 1:1 with the pc/pv version:
	   1/2 Mg2SiO4(r) + FeSiO3(p)  <->  1/2 Fe2SiO4(r) + MgSiO3(p)   */
	double dx, dmu = 0.5*(G_Mgol - G_Feol) - (G_Mgpv - G_Fepv);

	if (npv > nol*epsx){
	    int count = 0;
	    double dx0 = maxv(2*(q[1]-q[0])-q[2],0.)+epsx;
	    double dmudx, dmudx0 = dmu + eq_rnpv(dx0,q);
	    double dx1 = minv(-q[0]+2*q[1]-q[2], q[2]) - epsx, dmudx1 = dmu + eq_rnpv(dx1,q);
	    if (dmudx0 * dmudx1 > 0){ cout << "mcmc.cpp - eq_rnpv. bisec failed. " << scientific << dx0 << "\t" << dx1 << endl; exit(2); }
	    while (abs(dx1-dx0) > epsx && count < 1000){
		count++;
		dx    = (dx0+dx1)/2;
		dmudx = dmu + eq_rnpv(dx,q);
		if (dmudx*dmudx0 < 0){ dx1 = dx;  dmudx1 = dmudx; }
		else                 { dx0 = dx;  dmudx0 = dmudx; }
	    }
	}else{ dx = 0; }
	
	double nFeol = (q[2]-dx)*.5,         nFepv = dx;
        double nMgol = q[0]+q[2]-q[1]-nFeol, nMgpv = q[0]-2*nMgol;
	
	double E = nMgol*(G_Mgol + 2*log(nMgol/nol)) + nFeol*(G_Feol + 2*log(nFeol/nol));
	if (npv > 0 and dx > 0){
	    E += nMgpv*(G_Mgpv + log(nMgpv/npv)) + nFepv*(G_Fepv + log(nFepv/npv));
	}
	
        if (E < Ebest){
            ibest = i;           Ebest = E;
	    nMgol_best = nMgol;  nFeol_best = nFeol;  nMgpv_best = nMgpv;  nFepv_best = nFepv;
	    GMgol_best = G_Mgol; GFeol_best = G_Feol; GMgpv_best = G_Mgpv; GFepv_best = G_Fepv;
	}

	// cout << E << "\t" << id << endl;
    }
    // cout << endl;
    
    // cout << "dmu = " << dmudx0 << "\t" << dmudx1 << endl;
    // cout << q[0]+q[2]-q[1]-(q[2]-dx)*.5 << "\t" << (q[2] - dx)*0.5 << "\t" << q[0] - 2*(q[0]+q[2]-q[1]-(q[2]-dx)*.5) << "\t" << dx << endl;


    // cout << pairs[ibest] << " ";
    // cout << Ti << "\t" << Pi/1e9 << "\t" << pairs[ibest] << endl;

    // calculate melt composition based on (Mg,Fe)2SiO4 - (Mg,Fe)SiO3 composition
    tensor1d<double> delact(0.0,3);
    delact[0] = GMgol_best + 2*log(nMgol_best/nol) - GMgpv_best - log(nMgpv_best/npv)  - G_MgOl;    // MgO(l) activity
    delact[1] = GFeol_best + 2*log(nFeol_best/nol) - GFepv_best - log(nFepv_best/npv)  - G_FeOl;    // FeO(l) activity
    delact[2] = 2*(GMgpv_best + log(nMgpv_best/npv)) - GMgol_best - 2*log(nMgol_best/nol) - G_SiO2; // SiO2(l) activity
    
    tensor1d<double> r;
    int count = 0; bool accept = false;
    while (!accept){
        count++;
        if (count > 500)      { break; }
        else if (count%2 == 1){ tie(r, accept) = Newton(Wmix,delact); }
        else                  { tie(r, accept) = Newton_exp(Wmix,delact); }
    }
    
    return forward_as_tuple(pairs[ibest], Ebest, nFepv_best, r.sum()-1);
}
