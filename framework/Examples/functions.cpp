#include <armadillo>
#include "statespace.hpp"
#include "pdf.hpp"
using namespace arma;

/** Function Unsused **/
extern "C" colvec sirb(const colvec & parameters , const colvec & state, const double time, const double dt ) {
	const double gamma= 1.0/14.0;
	const double q = 1.0;
	
	double rho = parameters[0];

	double sk = state[0];
	double ik = state[1];
	double rk = state[2];
	double betak = state[3];

	colvec temp = state;

	temp[0] = sk + dt*(-betak*sk*ik);	 
	temp[1] = ik + dt*(betak*sk*ik - gamma*ik);
	temp[2] = rk + dt*(gamma*ik);
	temp[3] = betak;                                                                                                              	//
	return temp;
}

static double staticTime;


/***********************************************/
/****** SEIRD Model PLOS One 2025 ******/
/******************************************/

colvec modelSEIRD( const colvec & state, const double dt, double time, const colvec & parameters ) {
	const double q = parameters[0];
	const double beta0 = parameters[1];
		
	double sk = state[0];
	double ek = state[1];
	double ik = state[2];
	double rk = state[3];
	double dk = state[4];
	double betak = state[5];
	
	const double gamma_e = 1.0/15.0;
	const double gamma_i = 1.0; // 1.0/5.0;
	const double gamma_r = 1.0/11.0;
	const double gamma_d = 1.0/750.0;
	
	if (time == 0 ) {
		betak = beta0;
	}
	
	colvec temp = state;
		
	temp[0] = sk + dt*(-betak*sk*(ek + ik));	 
	temp[1] = ek + dt*(betak*sk*(ek + ik) - (gamma_i + gamma_e)*ek);
	temp[2] = ik + dt*(gamma_i*ek - (gamma_r + gamma_d)*ik);           
	temp[3] = rk + dt*(gamma_e*ek + gamma_r*ik);                
	temp[4] = dk + dt*(gamma_d*ik);               
	temp[5] = betak;                                                                                                          	//                                                                              	//
	return temp;
}

colvec hSEIRD = zeros<colvec>(1);
colvec _hSEIRD( const colvec & state, const mat & covariance, const colvec & parameters ) {
	double ik = state[2];

	hSEIRD[0] = ik;
	return hSEIRD;
}

// Declare all the jacobians for EKF
mat dfdxSEIRD (const colvec & state, const double dt, const colvec & parameters ) {
	const double q = parameters[0];
	const double beta0 = parameters[1];
		
	double sk = state[0];
	double ek = state[1];
	double ik = state[2];
	double rk = state[3];
	double dk = state[4];
	double betak = state[5];
	
	const double gamma_e = 1.0/15.0;
	const double gamma_i = 1.0; // 1.0/5.0;
	const double gamma_r = 1.0/11.0;
	const double gamma_d = 1.0/750.0;
	
	if (time == 0 ) {
		betak = beta0;
	}
	
	colvec temp = state;      

	return {{1.0 + dt*(-betak*(ek + ik)), dt*(-betak*sk), dt*(-betak*sk),0.0,0.0,dt*(-sk*(ek + ik))},
		{dt*(betak*(ek + ik)), 1.0 + dt*(betak*sk - (gamma_i + gamma_e)), dt*(betak*sk),0.0,0.0,dt*sk*(ek + ik)},
		{0.0,dt*gamma_i, 1.0 - dt*(gamma_r + gamma_d),0.0,0.0,0.0},
		{0.0, dt*gamma_e, dt*gamma_r,1.0,0.0,0.0},
		{0.0,0.0,dt*gamma_d,0.0,1.0,0.0},
		{0.0, 0.0, 0.0, 0.0, 0.0, 1.0}};
}               
	
mat dfdeSEIRD (const colvec & state, const double dt, const colvec & parameters ) {
	double q = parameters[0];
	
	return {{0.0, 0.0, 0.0, 0.0, 0.0, 0.0},
		{0.0, 0.0, 0.0, 0.0, 0.0, 0.0},
		{0.0, 0.0, 0.0, 0.0, 0.0, 0.0},
		{0.0, 0.0, 0.0, 0.0, 0.0, 0.0},
		{0.0, 0.0, 0.0, 0.0, 0.0, 0.0},
		{q*std::sqrt(dt), 0.0, 0.0, 0.0, 0.0, 0.0}};
}	

mat dhdxSEIRD (const colvec& , const colvec & parameters ) {
	return {0.0,0.0,1.0,0.0,0.0,0.0};

}

mat dhdeSEIRD (const colvec & state, const colvec & parameters ) {
	double ik = state[2];
	
	return {ik};
}


/***********************************************/
/********SEIRD Model Sudhi with ICs ********/
/******************************************/

colvec modelSEIRD_ic ( const colvec & state, const double dt, double time, const colvec & parameters ) {
	const double q = parameters[0];
	const double e0 = parameters[1];
	const double i0 = parameters[2];
	const double beta0 = parameters[3];
		
	double sk = state[0];
	double ek = state[1];
	double ik = state[2];
	double rk = state[3];
	double dk = state[4];
	double betak = state[5];
	
	const double gamma_e = 1.0/15.0;
	const double gamma_i = 1.0/5.0;
	const double gamma_r = 1.0/11.0;
	const double gamma_d = 1.0/750.0;
	
	if (time == 0 ) {
		ek = e0;
		ik = i0;
		betak = beta0;
	}
	
	colvec temp = state;
		
	temp[0] = sk + dt*(-betak*sk*(ek + ik));	 
	temp[1] = ek + dt*(betak*sk*(ek + ik) - (gamma_i + gamma_e)*ek);
	temp[2] = ik + dt*(gamma_i*ek - (gamma_r + gamma_d)*ik);           
	temp[3] = rk + dt*(gamma_e*ek + gamma_r*ik);                
	temp[4] = dk + dt*(gamma_d*ik);               
	temp[5] = betak;                                                                                                          	//                                                                              	//
	return temp;
}

colvec hSEIRD_ic = zeros<colvec>(1);
colvec _hSEIRD_ic( const colvec & state, const mat & covariance, const colvec & parameters ) {
	const double i0 = parameters[2];
	
	double ik = state[2];

	if (time == 0 ) {
		ik = i0;
	}

	hSEIRD_ic[0] = ik;
	return hSEIRD_ic;
}

// Declare all the jacobians for EKF
mat dfdxSEIRD_ic (const colvec & state, const double dt, const colvec & parameters ) {
	const double q = parameters[0];
	const double e0 = parameters[1];
	const double i0 = parameters[2];
	const double beta0 = parameters[3];
		
	double sk = state[0];
	double ek = state[1];
	double ik = state[2];
	double rk = state[3];
	double dk = state[4];
	double betak = state[5];
	
	const double gamma_e = 1.0/15.0;
	const double gamma_i = 1.0/5.0;
	const double gamma_r = 1.0/11.0;
	const double gamma_d = 1.0/750.0;
	
	if (time == 0 ) {
		ek = e0;
		ik = i0;
		betak = beta0;
	}
	
	colvec temp = state;      

	return {{1.0 + dt*(-betak*(ek + ik)), dt*(-betak*sk), dt*(-betak*sk),0.0,0.0,dt*(-sk*(ek + ik))},
		{dt*(betak*(ek + ik)), 1.0 + dt*(betak*sk - (gamma_i + gamma_e)), dt*(betak*sk),0.0,0.0,dt*sk*(ek + ik)},
		{0.0,dt*gamma_i, 1.0 - dt*(gamma_r + gamma_d),0.0,0.0,0.0},
		{0.0, dt*gamma_e, dt*gamma_r,1.0,0.0,0.0},
		{0.0,0.0,dt*gamma_d,0.0,1.0,0.0},
		{0.0, 0.0, 0.0, 0.0, 0.0, 1.0}};
}               
	
mat dfdeSEIRD_ic (const colvec & state, const double dt, const colvec & parameters ) {
	double q = parameters[0];
	
	return {{0.0, 0.0, 0.0, 0.0, 0.0, 0.0},
		{0.0, 0.0, 0.0, 0.0, 0.0, 0.0},
		{0.0, 0.0, 0.0, 0.0, 0.0, 0.0},
		{0.0, 0.0, 0.0, 0.0, 0.0, 0.0},
		{0.0, 0.0, 0.0, 0.0, 0.0, 0.0},
		{q*std::sqrt(dt), 0.0, 0.0, 0.0, 0.0, 0.0}};
}	

mat dhdxSEIRD_ic (const colvec& , const colvec & parameters ) {
	return {0.0,0.0,1.0,0.0,0.0,0.0};

}

mat dhdeSEIRD_ic (const colvec & state, const colvec & parameters ) {
	const double i0 = parameters[2];
	
	double ik = state[2];
	
	if (time == 0 ) {
		ik = i0;
	}
	
	return {ik};
}


/*************************************************************
*********************** ENFK SETUP ***********************  NOT USED / NOT TESTED
*************************************************************/
colvec modelEnKF( const colvec & state, const double dt, double time, const colvec & parameters ) {
	const double q = parameters[0];
	const double e0 = parameters[1];
	const double i0 = parameters[2];
	const double beta0 = parameters[3];
		
	double sk = state[0];
	double ek = state[1];
	double ik = state[2];
	double rk = state[3];
	double dk = state[4];
	double betak = state[5];
	
	const double gamma_e = 1.0/15.0;
	const double gamma_i = 1.0/5.0;
	const double gamma_r = 1.0/11.0;
	const double gamma_d = 1.0/750.0;
	
	colvec temp = state;
	
	if (time == 0 ) {
		ek = e0;
		ik = i0;
		betak = beta0;
	}
			
	temp[0] = sk + dt*(-betak*sk*(ek + ik));	 
	temp[1] = ek + dt*(betak*sk*(ek + ik) - (gamma_i + gamma_e)*ek);
	temp[2] = ik + dt*(gamma_i*ek - (gamma_r + gamma_d)*ik);           
	temp[3] = rk + dt*(gamma_e*ek + gamma_r*ik);                
	temp[4] = dk + dt*(gamma_d*ik);               
	temp[5] = betak + q*std::sqrt(dt)*randn();;               
	                                                                                                      	//                                                                              	//
	return temp;
}

colvec hs = zeros<colvec>(1);
colvec _hs( const colvec & state, const mat & covariance, const colvec & parameters ) {
	hs[0] = state[2]*(1.0 + std::sqrt(covariance.at(0,0))*randn());
	return hs;
}

//Log function
double logfunc( const colvec& d, const colvec&  state, const colvec& parameters, const mat& cov) {
		double diff = (d[0]/(state[2]+1.0e-10) - 1.0);
		return -0.5*log(2.0*datum::pi*cov.at(0,0)) - state[2] -0.5*diff*diff/cov.at(0,0);
}	
	

/*************************************************************
************************************ Build all the statespaces
*************************************************************/

///////// SUDHI SEIRD /////////////
extern "C" statespace mSEIRD = statespace(modelSEIRD, dfdxSEIRD, dfdeSEIRD, _hSEIRD, dhdxSEIRD, dhdeSEIRD, 6, 1);
extern "C" statespace mSEIRD_ic = statespace(modelSEIRD_ic, dfdxSEIRD_ic, dfdeSEIRD_ic, _hSEIRD_ic, dhdxSEIRD_ic, dhdeSEIRD_ic, 6, 1);
