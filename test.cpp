

void magma_ocean::check_mass(){
    double Mtop = 0., Mbot = 0.;
    for (int i=0; i<(n-1); i++){
	double rb = magma[i].getr();
	double ru = magma[i+1].getr();
	double dM = magma[i].getrho() * 4./3*pi*(cube(ru) - cube(rb));
	if (magma[i].getP()/1e9 < 75){
	    Mtop += dM;
	}else{
	    Mbot += dM;
	}
	cout << magma[i].getP()/1e9 << "\t" << dM << endl;
    }
    cout << "below / above: " << Mtop << "\t" << Mbot << "\t tot: " << Mtop + Mbot << endl;es
}

double magma_ocean::calc_Trheo_fit(double P){
    double Trheo;
    if (P>62e9){
	Trheo = 2491.1 +32.078*PGPa - 0.0899*(PGPa*PGPa);
    }
    else if (P<58e9){
	Trheo = 940.92 +88.646*PGPa -0.6102*(PGPa*PGPa);
    }
    else{
	Trheo = 4029.6752 + 146.1864*(PGPa-58)/6.;
    }
    return Trheo+4;
    // return 1770.3+ 50.293*PGPa - 0.191*(PGPa*PGPa);
}
