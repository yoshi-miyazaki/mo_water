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
    alpha = 3e-5;
    
    list_txt = s_list;
    /* for initialization, put all components in solid */
    n_melt = n_init;   m_comp = n_melt.size();  
    n_solid.resize(0.0,m_comp);  /* and put 0 for all melt components */
    
    /* store molar mass of each species */
    MoleculeData_G _md(list_txt,T0,P0);
    mass_spec.resize(0.0,m_comp);
    for (int i=0; i<m_comp; i++){ mass_spec[i] = _md[i].getWeight(); }
    
    /* store mass balance matrix */
    massBalance    _mb(_md);
    massm = _mb.get_massBalance();
    
    /*cout << " massm size: " << massm.nrows() << " , " << massm.mcols() << endl;
      for (int i=0; i<massm.nrows(); i++){
      for (int j=0; j<massm.mcols(); j++){ cout << massm[i][j] << "  "; }
      cout << endl;
      }*/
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
    massm = _mb.get_massBalance();
}
double gcell::melt_fraction(){
    /* calc volume fraction of melt
       ... applicable ONLY for the MgO-FeO-SiO2 ternary system */
    MoleculeData_G   slist(list_txt, T, P);
    massBalance      massbo(slist);
    Matrix<double>   massm  = massbo.get_massBalance().transpose();
    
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
}
void gcell::Gibbsmin_CG_simple(){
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
    n_melt = 0; n_solid = 0;  /* reset composition */
    for (int j=0; j<m_comp; j++){
        if (phase[j] == 1){ n_melt[j]  = nbest[j];}
        else              { n_solid[j] = nbest[j];}
    }    
}
void gcell::Gibbsmin_CG(){
    /* eliminate negligible mole amounts */
    tensor1d<double>  n_init = n_melt + n_solid;
    adjust_zero(n_init);
    
    /* for upper mantle... */
    string list_here = list_txt;
    double P_upper   = 26e9;
    if (P < P_upper and n_init.size() > 4){
	list_here = "./molecule_lower.txt";
	if (P < 19e9){      list_here = "./molecule_upper.txt"; }
	else if (P < 24e9){ list_here = "./molecule_trans.txt"; }
	
	MoleculeData_G    slist(list_here, T, P);
	tensor1d<double>  nconvert(0.0, slist.getnumofMolecule());
	
	/* transform n_init data to nconvert 
	   ... the last seven molecules have to be
	   --- MgSiO3, FeSiO3, MgO(p), FeO(p), MgO(l), FeO(l), SiO2(l)  */
	int diff = nconvert.size() - n_init.size();
	for (int j=0; j<(int)n_init.size(); j++){ nconvert[j+diff] = n_init[j]; }

	n_init = nconvert;
    }
    
    /* calc equilibrium compositions */
    MoleculeData_G    slist(list_here, T, P);
    gibbsminCG        res(slist, n_init);
    double            G0    = res.getGbest()*(R*T);
    tensor1d<double>  nbest = res.getnbest();
    
    /* try multiple rounds of calculation to ensure minimum, if necessary
       exist == n_init.size() means all species are present, so not much room for error */
    size_t exist = 0;
    for (size_t j=0; j<n_init.size(); j++){ if (nbest[j]>0){ exist++; } }

    tensor1d<double> nbest_low = nbest;
    if (exist != n_init.size()){
	/* perturb to lower T & higher P to ensure  */
	double eT = -10,  eP = 1e8;
	MoleculeData_G    slist_low(list_here, T+eT, P+eP);
	gibbsminCG        res_low(slist_low, n_init);

	nbest_low = res_low.getnbest();
	
	/* re-run calculation */
	gibbsminCG        res1(slist, nbest_low);
	double            G1 = res1.getGbest()*(R*T);
	// cout << "G comp: " << G0 << "\t" << G1 << "\t G0-G1 = " << G0-G1 << endl;
	
	/* pick the better one */
	if (G1 < G0){    nbest = res1.getnbest();  G0 = G1; }
    }
    
    
    /* perturb to calc alpha, rho, and Cp */
    double eT = -1, eP = 1e7;
    
    MoleculeData_G    slistT(list_here, T+eT, P);
    gibbsminCG        resT(slistT, nbest_low);         double GT = resT.getGbest()*(R*(T+eT));
    tensor1d<double>  nbestT = resT.getnbest();
    
    MoleculeData_G    slistTT(list_here, T+2*eT, P);
    gibbsminCG        resTT(slistTT, nbest_low);       double GTT= resTT.getGbest()*(R*(T+2*eT));
    tensor1d<double>  nbestTT = resTT.getnbest();
    
    MoleculeData_G    slistP(list_here, T, P+eP);
    gibbsminCG        resP(slistP, nbest_low);         double GP = resP.getGbest()*(R*T);
    tensor1d<double>  nbestP = resP.getnbest();
    
    MoleculeData_G    slistTP(list_here, T+eT, P+eP);
    gibbsminCG        resTP(slistTP, nbest_low);       double GTP= resTP.getGbest()*(R*(T+eT));
    tensor1d<double>  nbestTP = resTP.getnbest();
    
    bool isT  = issame_equili_species(nbest, nbestT);
    bool isTT = issame_equili_species(nbest, nbestTT);
    bool isP  = issame_equili_species(nbest, nbestP);
    bool isTP = issame_equili_species(nbest, nbestTP);

    if (isT==false or isTT==false or isP==false or isTP==false and 0){
	cout << endl << T << " K, " << P/1e9 << " GPa" << endl;
	for (int j=0; j<m_comp; j++){ cout << nbest[j] << "\t" << nbestT[j] << "\t" << nbestTT[j] << endl; }
	// exit(2);
    }

        /* for upper mantle... */
    if (P < P_upper and n_init.size() > 4){
	tensor1d<double> n_rewrite(0.0, n_melt.size());
	MoleculeData_G   slist_tmp(list_here, T, P);
	massBalance      massbo(slist_tmp);

	Matrix<double>   massm = massbo.get_massBalance();
	tensor1d<double> ns = nbest;
	for (int j=1; j<6; j++){ ns[nbest.size()-j] = 0.; }
	
	tensor1d<double> el = massm.transpose()*ns;
	
	//n_rewrite[0] = nbest[0]+nbest[2]+nbest[4]+nbest[6];  /* MgSiO3(p) */
	//n_rewrite[1] = nbest[1]+nbest[3]+nbest[5]+nbest[7];  /* FeSiO3(p) */
	//n_rewrite[2] = nbest[0]+nbest[2]+nbest[8];           /* MgO(p)    */
	//n_rewrite[3] = nbest[1]+nbest[3]+nbest[9];           /* FeO(p)    */

	if (el[0]+el[2]>0){
	    n_rewrite[0] = el[1]*el[0]/(el[0]+el[2]);          /* MgSiO3(p) */
	    n_rewrite[1] = el[1]*el[2]/(el[0]+el[2]);          /* FeSiO3(p) */
	    n_rewrite[2] = el[0]-el[1]*el[0]/(el[0]+el[2]);    /* MgO(p)    */
	    n_rewrite[3] = el[2]-el[1]*el[2]/(el[0]+el[2]);    /* FeO(p)    */
	}
	
	n_rewrite[2]+= nbest[nbest.size()-5];
	n_rewrite[3]+= nbest[nbest.size()-4];
	n_rewrite[4] = nbest[nbest.size()-3];
	n_rewrite[5] = nbest[nbest.size()-2];
	n_rewrite[6] = nbest[nbest.size()-1];
	
	// for (int j=0; j<(int)n_rewrite.size(); j++){ cout << n_rewrite[j] << "\t"; } cout << endl;

	
	for (int j=0; j<(int)nbest.size(); j++){ cout << nbest[j] << "\t"; } cout << endl;
	for (int j=0; j<(int)nbest.size(); j++){ cout << nbestP[j] << "\t"; } cout << endl;
	for (int j=0; j<(int)nbest.size(); j++){ cout << nbestT[j] << "\t"; } cout << endl;
	for (int j=0; j<(int)nbest.size(); j++){ cout << nbestTP[j] << "\t"; } cout << endl;
	
	nbest  = n_rewrite;
	n_init = nbest;
	m_comp = (int)nbest.size();
    }

    /* store result */
    tensor1d<int>    phase = res.getphase();
    int m_comp = nbest.size();
    if (m_comp != n_melt.size()){
        cout << "ERROR: no. of species not expected! " << m_comp;
        cout << " but, " << n_melt.size() << endl;
        for (int j=0; j<m_comp; j++){
            cout << slist[j].getMoleculeName()<<"\t"<<n_melt[j]<<" -> "<<nbest[j]<<endl;
        }
    }
    n_melt = 0; n_solid = 0;  /* reset composition */
    for (int j=0; j<m_comp; j++){
        if (phase[j] == 1){ n_melt[j]  = nbest[j];}
        else              { n_solid[j] = nbest[j];}
    }
    
    double  V0 =  (GP-G0)/eP; // calc_volume(T,    P, nbest);
    double  VT = (GTP-GT)/eP; // calc_volume(T+eT, P, nbestT);
    double  S0 = -(GT-G0)/eT,  ST = -(GTT-GT)/eT,  umass = n_init*mass_spec;
    alpha = (VT-V0)/(eT*(V0+VT)*.5);   rho = umass/V0;   Cp = T*(ST-S0)/(eT*umass);
    
    double mfT = resT.melt_vfrac(), mf0 = res.melt_vfrac();
    dphidT = (mfT - mf0)/eT;

    if (rhos==0){ rhos = rho; rhol = rho; }
    
    // cout << T << "\t" << P/1e9 << "\t" << melt_fraction() << "\t" << alpha << "\t" << Cp << "\t" << rho << "\t ->" << (umass/VT) << endl;    
}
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
double gcell::calc_volume(double T, double P, tensor1d<double>& nbest){
    /* calc volume for */

    MoleculeData_G    slist(list_txt, T, P);
    gibbsminCG        res(slist, nbest);
    tensor1d<double>  n0 = res.getnbest();
    double            G0 = res.getGbest() * (R*T);
	
    bool issame = false;   double GP = 0, eP = -1e7;
    vector<double> eP_vals = {1e8, 1e7, 1e6, -1e8, -1e7};
    for (double ePt : eP_vals){
	MoleculeData_G    slistP(list_txt, T, P+ePt);
	gibbsminCG        resP(slistP, nbest);
	tensor1d<double>  nbestP = resP.getnbest();

	GP     = resP.getGbest() * (R*T);
	issame = issame_equili_species(nbest, nbestP);

	if (issame){
	    // for (int j=0; j<m_comp; j++){ cout << nbest[j] << "\t" << n0[j] << "\t" << nbestP[j] << endl; }
	    eP = ePt; break;
	}
	cout << ePt/1e9 << " GPa, issame: " << (GP-G0)/ePt << endl;	
    }
    
    return (GP-G0)/eP;
}
double gcell::adiabat(){
    /* return adiabat gradient (al*T)/(rho*Cp) */
    if (alpha < 0 or alpha > 6e-3 or Cp < 0){
        double dT = recalc_adiabat(1.);
    }
    
    return (alpha*T)/(rho*Cp);
}
double gcell::recalc_adiabat(double plus){
    double pert  = plus*2*((double)rand()/RAND_MAX*2 - 1.0);
    double pertP = plus*((double)rand()/RAND_MAX*2 - 1.0)*1e8;
    double eT = 0.1 + 0.1*(double)rand()/RAND_MAX,  eP = 1e4 + 1e5*(double)rand()/RAND_MAX;
    tensor1d<double> n_init = n_melt + n_solid;
    // cout << "eT = " << eT<< " @" << T+pert << "K, P=" << (P+pertP)/1e9 << endl;
    
    MoleculeData_G    slist(list_txt, T+pert, P+pertP);
    gibbsminCG        res(slist, n_init);
    tensor1d<double>  nbest = res.getnbest();
    tensor1d<int>     phase = res.getphase();
    double            G0 = res.getGbest()*(R*(T+pert));
    
    int m_comp = nbest.size();
    n_melt = 0; n_solid = 0;  /* reset composition */
    for (int j=0; j<m_comp; j++){
        if (phase[j] == 1){ n_melt[j]  = nbest[j];}
        else              { n_solid[j] = nbest[j];}
    }
    
    MoleculeData_G    slistP(list_txt, T+pert, P+pertP+eP);
    gibbsminCG        resP(slistP, nbest);      double GP = resP.getGbest()*(R*(T+pert));
    tensor1d<double>  nP = resP.getnbest();
    
    MoleculeData_G    slistT(list_txt, T+pert+eT, P+pertP);
    gibbsminCG        resT(slistT, nbest);      double GT = resT.getGbest()*(R*(T+pert+eT));
    tensor1d<double>  nT = resT.getnbest();
    
    MoleculeData_G    slistTP(list_txt, T+pert+eT, P+pertP+eP);
    gibbsminCG        resTP(slistTP, nbest);    double GTP = resTP.getGbest()*(R*(T+pert+eT));
    tensor1d<double>  nTP = resTP.getnbest();
    
    MoleculeData_G    slistTT(list_txt, T+pert+2*eT, P+pertP);
    gibbsminCG        resTT(slistTT, nbest);    double GTT = resTT.getGbest()*(R*(T+pert+2*eT));
    tensor1d<double>  nTT = resTT.getnbest();
    
    double  V0 =  (GP-G0)/eP,  VT =  (GTP-GT)/eP,  umass = n_init*mass_spec;
    double  S0 = -(GT-G0)/eT,  ST = -(GTT-GT)/eT;
    alpha = (VT-V0)/(eT*V0);   Cp = T*(ST-S0)/(eT*umass);   rho = umass/V0;

    double mfT = resT.melt_vfrac(), mf0 = res.melt_vfrac();
    dphidT = (mfT - mf0)/eT;

    // cout << "\t S0: " << S0 << "\t ST: " << ST << endl;
    cout << "++  alpha = " << alpha << " , Cp = " << Cp << " ,rho = " << rho << endl;
    
    /*
    cout << "grid com: " << endl;
    for (int j=0; j<(int)nbest.size(); j++){ cout << nbest[j]<<"\t"<<nP[j]<<"\t"<<nT[j]<<"\t"<<nTP[j]<<"\t"<<nTT[j]<<endl; }
    */
    
    if (alpha < 0 or Cp < 0){ plus++; return recalc_adiabat(plus); }
    else  { cout << "res:" << (alpha*T)/(rho*Cp) << endl; return (alpha*T)/(rho*Cp); }
}
