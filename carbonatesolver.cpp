//one Cpp header file adapted from code by Mick Follows
#include "carbonglobals.cpp"
//#include "globals.h"
#include <cmath>
#include <iostream>

//c=================================================================
//c=================================================================
void setCcoeffs(double ttemp,double stemp)
{
    
/*
C
C     /============================================================\
C     | SUBROUTINE CARBON_COEFFS                                   |
C     | determine coefficients for surface carbon chemistry        |
C     | adapted from OCMIP2:  SUBROUTINE CO2CALC                   |
C     | mick follows, oct 1999                                     |
c     | minor changes to tidy, stephanie dutkiewicz, swd, aug 2002 |
C     \============================================================/
C INPUT
C       diclocal = total inorganic carbon (mol/m^3) 
C             where 1 T = 1 metric ton = 1000 kg
C       ta  = total alkalinity (eq/m^3) 
C       pt  = inorganic phosphate (mol/^3) 
C       sit = inorganic silicate (mol/^3) 
C       t   = temperature (degrees C)
C       s   = salinity (PSU)
C OUTPUT
C IMPORTANT: Some words about units - (JCO, 4/4/1999)
c     - Models carry tracers in mol/m^3 (on a per volume basis)
c     - Conversely, this routine, which was written by observationalists 
c       (C. Sabine and R. Key), passes input arguments in umol/kg  
c       (i.e., on a per mass basis)
c     - I have changed things slightly so that input arguments are in mol/m^3,
c     - Thus, all input concentrations (diclocal, ta, pt, and st) should be 
c       given in mol/m^3; output arguments "co2star" and "dco2star"  
c       are likewise be in mol/m^3.
C--------------------------------------------------------------------------
Adapted to C++, Phil Goodwin November 2005
Some variables now globals, this is now a function return type VOID.
*/
//C ttemp and stemp are local theta and salt 
       
//C LOCAL VARIABLES 
        double  t;
        double  s;
        double  tk;
        double  tk100;
        double  tk1002;
        double  dlogtk;
        double  sqrtis;
        double  sqrts;
        double  s15;
        double  scl;
        double  x1;
        double  x2;
        double  s2;
        double  xacc;
        double  invtk;
        double  is;
        double  is2;

/*
C.....................................................................
C OCMIP note:
C Calculate all constants needed to convert between various measured
C carbon species. References for each equation are noted in the code. 
C The original version C of this code was based on dicksons in Version 2 of 
C "Handbook of Methods C for the Analysis of the Various Parameters of 
C the Carbon Dioxide System in Seawater", DOE, 1994 (SOP No. 3, p25-26). 
C....................................................................
*/
           t = ttemp;
           s = stemp;
//C terms used more than once
           tk = 273.15 + t; //!I pass temp in K so no need for this: 273.15 + t
           tk100 = tk/100.0;
           tk1002=tk100*tk100;
           invtk=1.0/tk;
           dlogtk=log(tk);
           is=19.924*s/(1000.-1.005*s);
           is2=is*is;
           sqrtis=sqrt(is);
           s2=s*s;
           sqrts=sqrt(s);
           s15=pow(s,1.5);
           scl=s/1.80655;
//C------------------------------------------------------------------------
//C f = k0(1-pH2O)*correction term for non-ideality
//C Weiss & Price (1980, Mar. Chem., 8, 347-359; Eq 13 with table 6 values)
           ff = exp(-162.8301 + 218.2968/tk100  +
               90.9241*log(tk100) - 1.47696*tk1002 +
               s * (.025695 - .025225*tk100 + 
               0.0049867*tk1002));
//C------------------------------------------------------------------------
//C K0 from Weiss 1974
           ak0 = exp(93.4517/tk100 - 60.2409 + 
             23.3585 * log(tk100) +
             s * (0.023517 - 0.023656*tk100 + 
             0.0047036*tk1002));
//C------------------------------------------------------------------------
//C k1 = [H][HCO3]/[H2CO3]
//C k2 = [H][CO3]/[HCO3]
//C Millero p.664 (1995) using Mehrbach et al. data on seawater scale 
           ak1 = pow(10.0, (-1*(3670.7*invtk - 
               62.008 + 9.7944*dlogtk -
               0.0118 * s + 0.000116*s2)));
           ak2 = pow(10.0,(-1*(1394.7*invtk + 4.777 - 
               0.0184*s + 0.000118*s2)));
//C------------------------------------------------------------------------
//C kb = [H][BO2]/[HBO2]
//C Millero p.669 (1995) using data from dickson (1990)
           akb = exp((-8966.90 - 2890.53*sqrts - 77.942*s +
               1.728*s15 - 0.0996*s2)*invtk +
               (148.0248 + 137.1942*sqrts + 1.62142*s) +
               (-24.4344 - 25.085*sqrts - 0.2474*s) *
               dlogtk + 0.053105*sqrts*tk);
//C------------------------------------------------------------------------
//C k1p = [H][H2PO4]/[H3PO4]
//C DOE(1994) eq 7.2.20 with footnote using data from Millero (1974)
           ak1p = exp(-4576.752*invtk + 115.525 - 
               18.453*dlogtk +
               (-106.736*invtk + 0.69171)*sqrts +
               (-0.65643*invtk - 0.01844)*s);
//C------------------------------------------------------------------------
//C k2p = [H][HPO4]/[H2PO4]
//C DOE(1994) eq 7.2.23 with footnote using data from Millero (1974))
           ak2p = exp(-8814.715*invtk + 172.0883 - 
               27.927*dlogtk +
               (-160.340*invtk + 1.3566) * sqrts +
               (0.37335*invtk - 0.05778) * s);
//C------------------------------------------------------------------------
//C k3p = [H][PO4]/[HPO4]
//C DOE(1994) eq 7.2.26 with footnote using data from Millero (1974)
           ak3p = exp(-3070.75*invtk - 18.141 + 
               (17.27039*invtk + 2.81197) *
               sqrts + (-44.99486*invtk - 0.09984) * s);
//C------------------------------------------------------------------------
//C ksi = [H][SiO(OH)3]/[Si(OH)4]
//C Millero p.671 (1995) using data from Yao and Millero (1995)
           aksi = exp(-8904.2*invtk + 117.385 - 
               19.334*dlogtk +
               (-458.79*invtk + 3.5913) * sqrtis +
               (188.74*invtk - 1.5998) * is +
               (-12.1652*invtk + 0.07871) * is2 +
               log(1.0-0.001005*s));
//C------------------------------------------------------------------------
//C kw = [H][OH]
//C Millero p.670 (1995) using composite data
           akw = exp(-13847.26*invtk + 148.9652 - 
               23.6521*dlogtk + 
               (118.67*invtk - 5.977 + 1.0495 * dlogtk) *
               sqrts - 0.01615 * s);
//C------------------------------------------------------------------------
//C ks = [H][SO4]/[HSO4]
//C dickson (1990, J. chem. Thermodynamics 22, 113)
           aks = exp(-4276.1*invtk + 141.328 - 
               23.093*dlogtk +
               (-13856*invtk + 324.57 - 47.986*dlogtk)*sqrtis +
               (35474*invtk - 771.54 + 114.723*dlogtk)*is -
               pow(2698*invtk*is,1.5) + 1776*invtk*is2 +
               log(1.0 - 0.001005*s));
//C------------------------------------------------------------------------
//C kf = [H][F]/[HF]
//C dickson and Riley (1979) -- change pH scale to total
           akf = exp(1590.2*invtk - 12.641 + 1.525*sqrtis +
               log(1.0 - 0.001005*s) + 
               log(1.0 + (0.1400/96.062)*(scl)/aks));
//C------------------------------------------------------------------------
//C Calculate concentrations for borate, sulfate, and fluoride
//C Uppstrom (1974)
           bt = 0.000232 * scl/10.811;
//C Morris & Riley (1966)
           st = 0.14 * scl/96.062;
//C Riley (1965)
           ft = 0.000067 * scl/18.9984;
//C------------------------------------------------------------------------

        
        
}

//Attempt to use a void to return pCO2o, CO2star and CO3 all at once: Phil Goodwin 2011, based on:

/*CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
 CC  New efficient pCO2 solver, Mick Follows         CC
 CC                             Taka Ito             CC
 CC                             Stephanie Dutkiewicz CC
 CC  20 April 2003                                   CC
 CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
 CStartOfInterFace
 */
void carbonsolver(double t, double s, double diclocal, double ta, double phlocal, double po4local, int nitermax)//, int isopycnal, int location)
{
    /*
     C     /==========================================================\
     C     | SUBROUTINE CALC_PCO2                                    |
     C     |==========================================================|
     C     | surface ocean inorganic carbon chemistry to OCMIP2       |
     C     | regulations modified from OCMIP2 code;                   |
     C     | Mick Follows, MIT, Oct 1999.                             |
     C     \==========================================================/
     IMPLICIT NONE
     C       diclocal = total inorganic carbon (mol/m^3) 
     C             where 1 T = 1 metric ton = 1000 kg
     C       ta  = total alkalinity (eq/m^3) 
     C       pt  = inorganic phosphate (mol/^3) 
     C       sit = inorganic silicate (mol/^3) 
     C       t   = temperature (degrees C)
     C       s   = salinity (PSU)
     */
    
    
    //c
    double  pCO2surfloc;
    double  CO32minus;
    double  phguess;
    double  cag;
    double  bohg;
    double  hguess;
    double  gamm;
    double  hnew;
    double  co2s;
    double  h3po4g;
    double  h2po4g;
    double  hpo4g;  
    double  po4g;
    double  siooh3g;
    //c
    double  stuff;
    double  permil;
    int niter;
    //int nitermax;
    
    //c set number of iterations
    //nitermax = 50;
    //c define permil, conversion factor
    permil = 1.0 / 1024.5;
    
    /*c ---------------------------------------------------------------------
     C Change units from the input of mol/m^3 -> mol/kg:
     c (1 mol/m^3)  x (1 m^3/1024.5 kg)
     c where the ocean's mean surface density is 1024.5 kg/m^3
     c Note: mol/kg are actually what the body of this routine uses 
     c for calculations.  Units are reconverted back to mol/m^3 at the 
     c end of this routine.
     c To convert input in mol/m^3 -> mol/kg 
     */
    pt=po4local*permil; //pt*permil;
    sit=sit*permil;
    ta=ta*permil;
    diclocal=diclocal*permil;
    /*
     c ---------------------------------------------------------------------
     c set first guess for [H+]
     c if cold start, phlocal = 10.0**-8
     c otherwise, use last timesteps value for accurate initial guess
     */
    phguess = phlocal;
    //cmick - make estimate of htotal (hydrogen ion conc) using
    //cmick   appromate estimate of CA, carbonate alkalinity
    hguess = pow(10.0,-phguess);
    
    //CMICK - ITERATIVE VERSION FOR LOCAL COLD STARTS...
    for( niter = 1;niter < nitermax; niter ++)
    {
        
        //cmick - first estimate borate contribution using guess for [H+]
        bohg = bt*akb/(hguess+akb);
        //cmick - first estimate of contribution from phosphate
        //cmick based on Dickson and Goyet
        stuff = hguess*hguess*hguess 
        + (ak1p*hguess*hguess) 
        + (ak1p*ak2p*hguess)
        + (ak1p*ak2p*ak3p);
        h3po4g = (pt*hguess*hguess*hguess) / stuff;
        h2po4g = (pt*ak1p*hguess*hguess) / stuff;
        hpo4g  = (pt*ak1p*ak2p*hguess) / stuff;
        po4g   = (pt*ak1p*ak2p*ak3p) / stuff;
        
        //cmick - estimate contribution from silicate
        //cmick based on Dickson and Goyet
        siooh3g = sit*aksi / (aksi + hguess);
        
        //cmick - now estimate carbonate alkalinity
        cag = ta - bohg - (akw/hguess) + hguess
        - hpo4g - 2.0*po4g + h3po4g
        - siooh3g;
        
        //cmick - now evaluate better guess of hydrogen ion conc
        //cmick   htotal = [H+], hydrogen ion conc
        gamm  = diclocal/cag;
        stuff = (1.0-gamm)*(1.0-gamm)*ak1*ak1
        - 4.0*ak1*ak2*(1.0-2.0*gamm);
        hnew  = 0.5*( (gamm-1.0)*ak1 + sqrt(stuff) ); 
        //cmick - now determine [CO2*]
        co2s  = diclocal/
        (1.0 + (ak1/hnew) + (ak1*ak2/(hnew*hnew)));
        //cmick - return update pH to main routine
        
        phlocal = -1.0*( log10(hnew) );
        
        //CMICK - UPDATE GUESS OF [H+]
        hguess = hnew; 
        pCO2surfloc = co2s/ff;
        
    }
    //c ---------------------------------------------------------------
    //c surface pCO2 (following Dickson and Goyet, DOE...)
    
    //C ----------------------------------------------------------------
    //c Reconvert from mol/kg -> mol/m^3
    pt=pt/permil;
    sit=sit/permil;
    ta=ta/permil;
    diclocal=diclocal/permil;
    cag=cag/permil;
    co2s=co2s/permil;
    CO32minus = cag - (diclocal - co2s);
    
    
    //Now set carbon tracers in model to the values in this function
    //CO3 = CO32minus;
    //CO2star[isopycnal][location]= co2s;
    pCO2oc = pCO2surfloc;
    pH_surf = phlocal;
    
}

//c=================================================================
    
double getpCO2approx(double t, double s, double diclocal, double ta, double phlocal, double po4local, int nitermax)
{
    /*
     C     /==========================================================\
     C     | SUBROUTINE CALC_PCO2                                    |
     C     |==========================================================|
     C     | surface ocean inorganic carbon chemistry to OCMIP2       |
     C     | regulations modified from OCMIP2 code;                   |
     C     | Mick Follows, MIT, Oct 1999.                             |
     C     \==========================================================/
     IMPLICIT NONE
     C       diclocal = total inorganic carbon (mol/m^3) 
     C             where 1 T = 1 metric ton = 1000 kg
     C       ta  = total alkalinity (eq/m^3) 
     C       pt  = inorganic phosphate (mol/^3) 
     C       sit = inorganic silicate (mol/^3) 
     C       t   = temperature (degrees C)
     C       s   = salinity (PSU)
     */
    
    
    //c
    double  pCO2surfloc;
    double  CO32minus;
    double  phguess;
    double  cag;
    double  bohg;
    double  hguess;
    double  gamm;
    double  hnew;
    double  co2s;
    double  h3po4g;
    double  h2po4g;
    double  hpo4g;  
    double  po4g;
    double  siooh3g;
    //c
    double  stuff;
    double  permil;
    int niter;
    //int nitermax;
    
    //c set number of iterations
    //nitermax = 50;
    //c define permil, conversion factor
    permil = 1.0 / 1024.5;
    
    /*c ---------------------------------------------------------------------
     C Change units from the input of mol/m^3 -> mol/kg:
     c (1 mol/m^3)  x (1 m^3/1024.5 kg)
     c where the ocean's mean surface density is 1024.5 kg/m^3
     c Note: mol/kg are actually what the body of this routine uses 
     c for calculations.  Units are reconverted back to mol/m^3 at the 
     c end of this routine.
     c To convert input in mol/m^3 -> mol/kg 
     */
    pt=po4local*permil; //pt*permil;
    sit=sit*permil;
    ta=ta*permil;
    diclocal=diclocal*permil;
    /*
     c ---------------------------------------------------------------------
     c set first guess for [H+]
     c if cold start, phlocal = 10.0**-8
     c otherwise, use last timesteps value for accurate initial guess
     */
    phguess = phlocal;
    //cmick - make estimate of htotal (hydrogen ion conc) using
    //cmick   appromate estimate of CA, carbonate alkalinity
    hguess = pow(10.0,-phguess);
    
    //CMICK - ITERATIVE VERSION FOR LOCAL COLD STARTS...
    for( niter = 1;niter < nitermax; niter ++)
    {
        
        //cmick - first estimate borate contribution using guess for [H+]
        bohg = bt*akb/(hguess+akb);
        //cmick - first estimate of contribution from phosphate
        //cmick based on Dickson and Goyet
        stuff = hguess*hguess*hguess 
        + (ak1p*hguess*hguess) 
        + (ak1p*ak2p*hguess)
        + (ak1p*ak2p*ak3p);
        h3po4g = (pt*hguess*hguess*hguess) / stuff;
        h2po4g = (pt*ak1p*hguess*hguess) / stuff;
        hpo4g  = (pt*ak1p*ak2p*hguess) / stuff;
        po4g   = (pt*ak1p*ak2p*ak3p) / stuff;
        
        //cmick - estimate contribution from silicate
        //cmick based on Dickson and Goyet
        siooh3g = sit*aksi / (aksi + hguess);
        
        //cmick - now estimate carbonate alkalinity
        cag = ta - bohg - (akw/hguess) + hguess
        - hpo4g - 2.0*po4g + h3po4g
        - siooh3g;
        
        //cmick - now evaluate better guess of hydrogen ion conc
        //cmick   htotal = [H+], hydrogen ion conc
        gamm  = diclocal/cag;
        stuff = (1.0-gamm)*(1.0-gamm)*ak1*ak1
        - 4.0*ak1*ak2*(1.0-2.0*gamm);
        hnew  = 0.5*( (gamm-1.0)*ak1 + sqrt(stuff) ); 
        //cmick - now determine [CO2*]
        co2s  = diclocal/
        (1.0 + (ak1/hnew) + (ak1*ak2/(hnew*hnew)));
        //cmick - return update pH to main routine
        
        phlocal = -1.0*( log10(hnew) );
        
        //CMICK - UPDATE GUESS OF [H+]
        hguess = hnew; 
        pCO2surfloc = co2s/ff;
        
    }
    //c ---------------------------------------------------------------
    //c surface pCO2 (following Dickson and Goyet, DOE...)
    
    //C ----------------------------------------------------------------
    //c Reconvert from mol/kg -> mol/m^3
    pt=pt/permil;
    sit=sit/permil;
    ta=ta/permil;
    diclocal=diclocal/permil;
    cag=cag/permil;
    co2s=co2s/permil;
    CO32minus = cag - (diclocal - co2s);
    
    
    //Now return pCO2 for the input conditions    
    return pCO2surfloc;
    
    
}

//c=================================================================

//c=================================================================
//This needs redoing////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////////////////////////
double getCsatapprox(double t, double s, double diclocal, double ta, double phlocal, double po4local, double pCO2local, int nitermax)
{
    /*
     C     /==========================================================\
     C     | SUBROUTINE CALC_PCO2                                    |
     C     |==========================================================|
     C     | surface ocean inorganic carbon chemistry to OCMIP2       |
     C     | regulations modified from OCMIP2 code;                   |
     C     | Mick Follows, MIT, Oct 1999.                             |
     C     \==========================================================/
     IMPLICIT NONE
     C       diclocal = total inorganic carbon (mol/m^3) 
     C             where 1 T = 1 metric ton = 1000 kg
     C       ta  = total alkalinity (eq/m^3) 
     C       pt  = inorganic phosphate (mol/^3) 
     C       sit = inorganic silicate (mol/^3) 
     C       t   = temperature (degrees C)
     C       s   = salinity (PSU)
     */
    
    
    //c
    double  pCO2surfloc;
    double  CO32minus;
    double  phguess;
    double  cag;
    double  bohg;
    double  hguess;
    double  gamm;
    double  hnew;
    double  co2s;
    double  h3po4g;
    double  h2po4g;
    double  hpo4g;  
    double  po4g;
    double  siooh3g;
    //c
    double  stuff;
    double  permil;
    int niter;
    //int nitermax;
    
    //c set number of iterations
    //nitermax = 50;
    //c define permil, conversion factor
    permil = 1.0 / 1024.5;
    
    /*c ---------------------------------------------------------------------
     C Change units from the input of mol/m^3 -> mol/kg:
     c (1 mol/m^3)  x (1 m^3/1024.5 kg)
     c where the ocean's mean surface density is 1024.5 kg/m^3
     c Note: mol/kg are actually what the body of this routine uses 
     c for calculations.  Units are reconverted back to mol/m^3 at the 
     c end of this routine.
     c To convert input in mol/m^3 -> mol/kg 
     */
    pt=po4local*permil; //pt*permil;
    sit=sit*permil;
    ta=ta*permil;
    diclocal=diclocal*permil;
    /*
     c ---------------------------------------------------------------------
     c set first guess for [H+]
     c if cold start, phlocal = 10.0**-8
     c otherwise, use last timesteps value for accurate initial guess
     */
    phguess = phlocal;
    //cmick - make estimate of htotal (hydrogen ion conc) using
    //cmick   appromate estimate of CA, carbonate alkalinity
    hguess = pow(10.0,-phguess);
    
    
    //CMICK - ITERATIVE VERSION FOR LOCAL COLD STARTS...
    for( niter = 1;niter < nitermax; niter ++)
    {
        
        //cmick - first estimate borate contribution using guess for [H+]
        bohg = bt*akb/(hguess+akb);
        //cmick - first estimate of contribution from phosphate
        //cmick based on Dickson and Goyet
        stuff = hguess*hguess*hguess 
        + (ak1p*hguess*hguess) 
        + (ak1p*ak2p*hguess)
        + (ak1p*ak2p*ak3p);
        h3po4g = (pt*hguess*hguess*hguess) / stuff;
        h2po4g = (pt*ak1p*hguess*hguess) / stuff;
        hpo4g  = (pt*ak1p*ak2p*hguess) / stuff;
        po4g   = (pt*ak1p*ak2p*ak3p) / stuff;
        
        //cmick - estimate contribution from silicate
        //cmick based on Dickson and Goyet
        siooh3g = sit*aksi / (aksi + hguess);
        
        //cmick - now estimate carbonate alkalinity
        cag = ta - bohg - (akw/hguess) + hguess
        - hpo4g - 2.0*po4g + h3po4g
        - siooh3g;
        
        //cmick - now evaluate better guess of hydrogen ion conc
        //cmick   htotal = [H+], hydrogen ion conc
        gamm  = diclocal/cag;
        stuff = (1.0-gamm)*(1.0-gamm)*ak1*ak1
        - 4.0*ak1*ak2*(1.0-2.0*gamm);
        hnew  = 0.5*( (gamm-1.0)*ak1 + sqrt(stuff) ); 
        //cmick - now determine [CO2*]
        co2s  = diclocal/
        (1.0 + (ak1/hnew) + (ak1*ak2/(hnew*hnew)));
        //cmick - return update pH to main routine
        
        phlocal = -1.0*( log10(hnew) );
        
        //CMICK - UPDATE GUESS OF [H+]
        hguess = hnew; 
        pCO2surfloc = co2s/ff;
        //Try adjusting diclocal to half the difference
        diclocal += 0.05*( (pCO2local - pCO2surfloc)*ff*(1.0 + (ak1/hnew) + (ak1*ak2/(hnew*hnew))) ) ;
        
    }
    //c ---------------------------------------------------------------
    //c surface pCO2 (following Dickson and Goyet, DOE...)
    
    //C ----------------------------------------------------------------
    //c Reconvert from mol/kg -> mol/m^3
    pt=pt/permil;
    sit=sit/permil;
    ta=ta/permil;
    diclocal=diclocal/permil;
    cag=cag/permil;
    co2s=co2s/permil;
    CO32minus = cag - (diclocal - co2s);
    
    
    //Now return pCO2 for the input conditions    
    return diclocal;
    
    
}

//c=================================================================


