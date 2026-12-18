import numpy as np
import os, warnings
from load_All_Models import load_models
from scipy.interpolate import griddata
import matplotlib
import matplotlib.pyplot as plt
from importable_MTR_function import get_MTR
warnings.filterwarnings('ignore')
from scipy import integrate
from astropy.constants import R_sun, pc
from numba import njit, jit
from dust_extinction.parameter_averages import G23
import astropy.units as u
from decimal import Decimal, getcontext



@njit
def two_unique_values(arr):
    v0 = arr[0]
    v1 = -1.0
    found_second = False
    
    for i in range(1, arr.shape[0]):
        if arr[i] != v0:
            v1 = arr[i]
            found_second = True
            break
    
    if not found_second:   return v0, v0  # degenerate case
    
    # ensure ordering
    if v0 < v1:   return v0, v1
    else:         return v1, v0



class Fit_phot(object):
	#def air_wl_to_vacuum_wl(lambda_air):
	#	""" convert air to vacuum wavelengths"""
	#	
	#	s = 10**4 / lambda_air
	#	n = 1 + 0.00008336624212083 + 0.02408926869968 / (130.1065924522 - np.square(s)) + 0.0001599740894897 / (38.92568793293 - np.square(s))
	#	lambda_vac = lambda_air *  n
	#	return lambda_vac
	
	
	#def air_wl_to_vacuum_wl(lambda_air):
	#	lambda_vac=[]
	#	for alambda in lambda_air:
	#		alambda=Decimal(alambda)
	#
	#		# Set the desired precision (can be increased if needed)
	#		getcontext().prec = 28
	#		
	#		"""Convert air to vacuum wavelength using high precision."""
	#		
	#		# Ensure lambda_air is a Decimal
	#		
	#		s = Decimal('10000') / alambda
	#		
	#		# Rewriting the refractive index n calculation with Decimals
	#		n = (
	#		Decimal('1')
	#		+ Decimal('0.00008336624212083')
	#		+ Decimal('0.02408926869968') / (Decimal('130.1065924522') - s**2)
	#		+ Decimal('0.0001599740894897') / (Decimal('38.92568793293') - s**2)
	#		)
	#		
	#		lambda_vac.append(float(alambda * n))
	#	return np.asarray(lambda_vac)
	
	@njit
	def air_wl_to_vacuum_wl2(lambda_air):
	    lambda_air = np.asarray(lambda_air, dtype=np.float64)
	    
	    s = 10000.0 / lambda_air
	    s2 = s * s
	    
	    n = 1.0 + 0.00008336624212083 + 0.02408926869968 / (130.1065924522 - s2) + 0.0001599740894897 / (38.92568793293 - s2)
	    
	    return lambda_air * n



	@njit
	def return_model_spectrum_DA(wl_all1_N, ref_wl, cut_limits_min, cut_limits_max, Grav1_N, flux1_N, Teff1_N, temperature_star, logg_star):
		""" return model spectrum to fit photometry with a DA. note that the wavelength spacing could be slightly different compared to what is used for spectroscopy """
		
		# interpolate for a model at the reference wavelength with this mcmc interation	
		
		
		wl_grid = np.unique(wl_all1_N)
		T0, T1 = two_unique_values(Teff1_N)
		G0, G1 = two_unique_values(Grav1_N)
		
		maskT0 = Teff1_N==T0;    maskT1 = Teff1_N==T1
		maskG0 = Grav1_N==G0;    maskG1 = Grav1_N==G1
		
		model_spectrum = (flux1_N[maskT0 & maskG0] * (T1 - temperature_star) * (G1 - logg_star) +           flux1_N[maskT1 & maskG0] * (temperature_star - T0) * (G1 - logg_star) +            flux1_N[maskT0 & maskG1] * (T1 - temperature_star) * (logg_star - G0) +            flux1_N[maskT1 & maskG1] * (temperature_star - T0) * (logg_star - G0)           ) / ((T1 - T0) * (G1 - G0))
		
		
		wl_min = wl_grid[0]  # because I did npunique above, the wl_grid is ordered, so the first element is the min and the last element is the max
		wl_max = wl_grid[-1]
		fine_grid=np.linspace(wl_min,wl_max,int((wl_max - wl_min)*10)) # 0.1AA spacing
		
		
		model_spectrum=np.interp(fine_grid, wl_grid, model_spectrum)
		
		return fine_grid, model_spectrum
		


	#@njit
	# temperature grid for DBs is irregular. Don't try to speed it up and accept the griddata way
	def return_model_spectrum_DBA(wl_all1_N, ref_wl, cut_limits_min, cut_limits_max, Grav1_N, flux1_N, Teff1_N, HoverHe1_N, temperature_star, logg_star, HoverHe_star):
		""" return model spectrum to fit photometry with a DB/DBA/DC with varied H/He """
		
		
		# interpolate for a model at the reference wavelength with this mcmc interation	
		wl_grid, unique_Ts, unique_Gs, unique_HoverHes = np.unique(wl_all1_N), np.unique(Teff1_N), np.unique(Grav1_N), np.unique(HoverHe1_N)
		model_spectrum=griddata(np.array([Teff1_N, wl_all1_N, Grav1_N, HoverHe1_N]).T, flux1_N, np.array([np.full((len(wl_grid),),temperature_star), wl_grid, np.full((len(wl_grid),),logg_star), np.full((len(wl_grid),),HoverHe_star)]).T, method="linear")
		
		if ref_wl>6500:     fine_grid=np.linspace(wl_grid[0],wl_grid[-1],int((wl_grid[-1] - wl_grid[0])*10)) # 0.1AA spacing
		elif ref_wl>4500:   fine_grid=np.linspace(wl_grid[0],wl_grid[-1],int((wl_grid[-1] - wl_grid[0])*10)) # 0.1AA spacing
		elif ref_wl>4200:   fine_grid=np.linspace(wl_grid[0],wl_grid[-1],int((wl_grid[-1] - wl_grid[0])*10)) # 0.1AA spacing
		else:               fine_grid=np.linspace(wl_grid[0],wl_grid[-1],int((wl_grid[-1] - wl_grid[0])*10)) # 0.1AA spacing
		
		model_spectrum=np.interp(fine_grid, wl_grid, model_spectrum)
		
		return fine_grid, model_spectrum
	
	
	@njit
	# temperature grid for DBs is irregular. Don't try to speed it up and accept the griddata way
	def return_model_spectrum_subdwarf(wl_all1_N, min_wl, max_wl, Grav1_N, flux1_N, Teff1_N, HoverHe1_N, temperature_star, logg_star, HoverHe_star):
		mask_logg_wl = ((wl_all1_N >= min_wl) & (wl_all1_N <= max_wl))
		Grav_N_N = Grav1_N[mask_logg_wl];   wl_all_N_N=wl_all1_N[mask_logg_wl];    flux_N_N=flux1_N[mask_logg_wl];    Teff_N_N=Teff1_N[mask_logg_wl];    HoverHe_N_N = HoverHe1_N[mask_logg_wl]
		
		
		# interpolate for a model at the reference wavelength with this mcmc interation	
		wl_grid, unique_Ts, unique_Gs, unique_HoverHes = np.unique(wl_all_N_N), np.unique(Teff_N_N), np.unique(Grav_N_N), np.unique(HoverHe_N_N)
		
		Temp_d = (temperature_star-unique_Ts[0]) / (unique_Ts[1]-unique_Ts[0])
		logg_d = (logg_star-unique_Gs[0]) / (unique_Gs[1]-unique_Gs[0])
		HoverHe_d = (HoverHe_star-unique_HoverHes[0]) / (unique_HoverHes[1]-unique_HoverHes[0])
		
		
		# https://en.wikipedia.org/wiki/Trilinear_interpolation
		#### worked example:
		# t1, t2 = 27000, 28000
		# logg1, logg2 = 5, 5.2
		# HoverHe1, HoverHe2 = -4.55, -4.05
		
		# c000 ->   t1 = 27000, logg1 = 5, HoverHe1 = -4.55         ->   t1 = unique_Ts[0], logg1 = unique_Gs[0], HoverHe1=unique_HoverHes[0]
		# c001 ->   t1 = 27000, logg1 = 5, HoverHe1 = -4.05         ->   t1 = unique_Ts[0], logg1 = unique_Gs[0], HoverHe1=unique_HoverHes[1]
		# c010 ->   t1 = 27000, logg1 = 5.2, HoverHe1 = -4.55       ->   t1 = unique_Ts[0], logg1 = unique_Gs[1], HoverHe1=unique_HoverHes[0]
		# c011 ->   t1 = 27000, logg1 = 5.2, HoverHe1 = -4.05       ->   t1 = unique_Ts[0], logg1 = unique_Gs[1], HoverHe1=unique_HoverHes[1]
		
		
		# c100 ->   t1 = 28000, logg1 = 5, HoverHe1 = -4.55         ->   t1 = unique_Ts[1], logg1 = unique_Gs[0], HoverHe1=unique_HoverHes[0]
		# c101 ->   t1 = 28000, logg1 = 5, HoverHe1 = -4.05         ->   t1 = unique_Ts[1], logg1 = unique_Gs[0], HoverHe1=unique_HoverHes[1]
		# c110 ->   t1 = 28000, logg1 = 5.2, HoverHe1 = -4.55       ->   t1 = unique_Ts[1], logg1 = unique_Gs[1], HoverHe1=unique_HoverHes[0]
		# c111 ->   t1 = 28000, logg1 = 5.2, HoverHe1 = -4.05       ->   t1 = unique_Ts[1], logg1 = unique_Gs[1], HoverHe1=unique_HoverHes[1]
		
		
		
		mask_Ts_equal_uniqueT0 = Teff_N_N==unique_Ts[0];    mask_Ts_equal_uniqueT1 = Teff_N_N==unique_Ts[1]
		mask_Gs_equal_uniqueG0 = Grav_N_N==unique_Gs[0];    mask_Gs_equal_uniqueG1 = Grav_N_N==unique_Gs[1]
		mask_Hs_equal_uniqueH0 = HoverHe_N_N==unique_HoverHes[0];   mask_Hs_equal_uniqueH1 = HoverHe_N_N==unique_HoverHes[1]
		
		
		
		c00 = flux_N_N[mask_Ts_equal_uniqueT0 & mask_Gs_equal_uniqueG0 & mask_Hs_equal_uniqueH0]   * (1-Temp_d)  +  flux_N_N[mask_Ts_equal_uniqueT1 & mask_Gs_equal_uniqueG0 & mask_Hs_equal_uniqueH0] *Temp_d
		c01 = flux_N_N[mask_Ts_equal_uniqueT0 & mask_Gs_equal_uniqueG0 & mask_Hs_equal_uniqueH1]   * (1-Temp_d)  +  flux_N_N[mask_Ts_equal_uniqueT1 & mask_Gs_equal_uniqueG0 & mask_Hs_equal_uniqueH1] *Temp_d
		c10 = flux_N_N[mask_Ts_equal_uniqueT0 & mask_Gs_equal_uniqueG1 & mask_Hs_equal_uniqueH0]   * (1-Temp_d)  +  flux_N_N[mask_Ts_equal_uniqueT1 & mask_Gs_equal_uniqueG1 & mask_Hs_equal_uniqueH0] *Temp_d
		c11 = flux_N_N[mask_Ts_equal_uniqueT0 & mask_Gs_equal_uniqueG1 & mask_Hs_equal_uniqueH1]   * (1-Temp_d)  +  flux_N_N[mask_Ts_equal_uniqueT1 & mask_Gs_equal_uniqueG1 & mask_Hs_equal_uniqueH1] *Temp_d
		
		
		c0 = c00*(1-logg_d) + (c10*logg_d)
		c1 = c01*(1-logg_d) + (c11*logg_d)
		
		model_spectrum = c0*(1-HoverHe_d) + c1*HoverHe_d
		
		
		fine_grid=np.linspace(np.amin(wl_grid),np.amax(wl_grid),int((np.amax(wl_grid) - np.amin(wl_grid))*10)) # 0.1AA spacing
		model_spectrum=np.interp(fine_grid, wl_grid, model_spectrum)
		
		
		return fine_grid, model_spectrum



	
		
	def fit_phot_SED_double(Grav1_N, wl_all1_N, flux1_N, Teff1_N, HoverHe1_N, Grav2_N, wl_all2_N, flux2_N, Teff2_N, HoverHe2_N, T1, logg1, HoverHe1, T2, logg2, HoverHe2, min_wl=2000, max_wl=10000,starType1="DA", starType2="DA", R1=None, R2=None, parallax=None, red=None,return_indiv_stars=False, extinction_law=None):
		""" combine two spectra with scaling and reden the model to fit photometry """
		
		mask_logg_wl_1 = (wl_all1_N > min_wl) & (wl_all1_N < max_wl)
		if starType1=="DA" or starType1=="DB" or starType1=="DC" or starType1=="ELM":
			Grav1_N, wl_all1_N, flux1_N, Teff1_N = Grav1_N[mask_logg_wl_1], wl_all1_N[mask_logg_wl_1], flux1_N[mask_logg_wl_1], Teff1_N[mask_logg_wl_1]
			model_wl1, model_spectrum_star1 = Fit_phot.return_model_spectrum_DA(wl_all1_N, 0, 0, 0, Grav1_N, flux1_N, Teff1_N, T1, logg1)
			
		elif starType1=="DBA":
			Grav1_N, wl_all1_N, flux1_N, Teff1_N, HoverHe1_N = Grav1_N[mask_logg_wl_1], wl_all1_N[mask_logg_wl_1], flux1_N[mask_logg_wl_1], Teff1_N[mask_logg_wl_1], HoverHe1_N[mask_logg_wl_1]
			model_wl1, model_spectrum_star1 = Fit_phot.return_model_spectrum_DBA(wl_all1_N, 0, 0, 0, Grav1_N, flux1_N, Teff1_N, HoverHe1_N, T1, logg1, HoverHe_star=HoverHe1)
		
		
		
		mask_logg_wl_2 = (wl_all2_N > min_wl) & (wl_all2_N < max_wl)
		if starType2=="DA" or starType2=="DB" or starType2=="DC" or starType2=="ELM":
			Grav2_N, wl_all2_N, flux2_N, Teff2_N = Grav2_N[mask_logg_wl_2], wl_all2_N[mask_logg_wl_2], flux2_N[mask_logg_wl_2], Teff2_N[mask_logg_wl_2]
			model_wl2, model_spectrum_star2 = Fit_phot.return_model_spectrum_DA(wl_all2_N, 0, 0, 0, Grav2_N, flux2_N, Teff2_N, T2, logg2)
			
			
		elif starType2=="DBA":
			Grav2_N, wl_all2_N, flux2_N, Teff2_N, HoverHe2_N = Grav2_N[mask_logg_wl_2], wl_all2_N[mask_logg_wl_2], flux2_N[mask_logg_wl_2], Teff2_N[mask_logg_wl_2], HoverHe2_N[mask_logg_wl_2]
			model_wl2, model_spectrum_star2 = Fit_phot.return_model_spectrum_DBA(wl_all2_N, 0, 0, 0, Grav2_N, flux2_N, Teff2_N, HoverHe2_N, T2, logg2, HoverHe_star=HoverHe2)
		
		
		
		if not np.array_equal(model_wl1,model_wl2):
			# i'm allowing slack on the models so they extend the full wl range of the transmission curve, so here I choose the biggest min and smallest max to ensure that both stars have a valid interpolation range
			min_wl1 = np.amin(model_wl1);  min_wl2 = np.amin(model_wl2);   min_wl = np.amax(np.array([min_wl1, min_wl2]))
			max_wl1 = np.amax(model_wl1);  max_wl2 = np.amax(model_wl2);   max_wl = np.amin(np.array([max_wl1, max_wl2]))
		
			
			model_wl = np.linspace(min_wl, max_wl, int((max_wl - min_wl)*10))
			model_spectrum_star1=np.interp(model_wl, model_wl1, model_spectrum_star1)
			model_spectrum_star2=np.interp(model_wl, model_wl2, model_spectrum_star2)
		else: model_wl=model_wl1
		
		
		D=(1000/parallax) * pc.value
		
		
		factor1=4*(R1*R_sun.value)**2;  factor2=4*(R2*R_sun.value)**2
		
		
		if False:
			plt.plot(model_wl, factor1 * model_spectrum_star1,c='r');   plt.plot(model_wl, factor2 * model_spectrum_star2,c='g')
			plt.title(str(R1) + "   " + 	str(R2));   plt.show();   plt.close()
		
		spec = (factor1 * model_spectrum_star1  +  factor2 * model_spectrum_star2) *  1E23 * np.pi/D**2 # was in erg/cm^2/s/Hz, putting into Jy
		
		
		extinction_value = extinction_law.extinguish(model_wl*u.AA, Ebv=red)
		
		spec *= extinction_value
		
		#plt.plot(model_wl, spec,c='r');   plt.plot(model_wl, spectrum_ext,c='g');   plt.show()
		
		if return_indiv_stars==False:  return model_wl, spec
		elif return_indiv_stars=="forSpectrum":
			return model_wl, spec, model_spectrum_star1, model_spectrum_star2
		else:
			spec1 = factor1 * model_spectrum_star1 *  1E23 * np.pi/D**2 # was in erg/cm^2/s/Hz, putting into Jy
			spec2 = factor2 * model_spectrum_star2 *  1E23 * np.pi/D**2 # was in erg/cm^2/s/Hz, putting into Jy
			spec1 *= extinction_value
			spec2 *= extinction_value
			return model_wl, spec, spec1, spec2
	
	
	
	
	def fit_phot_SED_single(Grav1_N, wl_all1_N, flux1_N, Teff1_N, HoverHe1_N, T1, logg1, HoverHe1, min_wl=2000, max_wl=10000, starType1="DA", R1=None, parallax=None, red=None, extraflux=0, ignore_absolute_flux_phot=False, extinction_law=None):
		""" scale one spectrum and reden the model to fit photometry """
		if not isinstance(R1, list):
			mask_logg_wl_1 = (wl_all1_N > min_wl) & (wl_all1_N < max_wl)
			if starType1=="DA" or starType1=="DB" or starType1=="DC" or starType1=="ELM":
				Grav1_N, wl_all1_N, flux1_N, Teff1_N = Grav1_N[mask_logg_wl_1], wl_all1_N[mask_logg_wl_1], flux1_N[mask_logg_wl_1], Teff1_N[mask_logg_wl_1]
				model_wl1, model_spectrum_star1 = Fit_phot.return_model_spectrum_DA(wl_all1_N, 0, 0, 0, Grav1_N, flux1_N, Teff1_N, T1, logg1)
			elif starType1=="DBA":
				Grav1_N, wl_all1_N, flux1_N, Teff1_N, HoverHe1_N = Grav1_N[mask_logg_wl_1], wl_all1_N[mask_logg_wl_1], flux1_N[mask_logg_wl_1], Teff1_N[mask_logg_wl_1], HoverHe1_N[mask_logg_wl_1]
				model_wl1, model_spectrum_star1 = Fit_phot.return_model_spectrum_DBA(wl_all1_N, 0, 0, 0, Grav1_N, flux1_N, Teff1_N, HoverHe1_N, T1, logg1, HoverHe_star=HoverHe1)
				
			elif starType1.startswith("sd"):
				model_wl1, model_spectrum_star1 = Fit_phot.return_model_spectrum_subdwarf(wl_all1_N, min_wl, max_wl, Grav1_N, flux1_N, Teff1_N, HoverHe1_N, T1, logg1, HoverHe1)
			
			
			if ignore_absolute_flux_phot:
			    spec = model_spectrum_star1 * extinction_law.extinguish(model_wl1*u.AA, Ebv=red)
			else:
			    D=(1000/parallax) *pc.value
			    
			    factor1=4*(R1*R_sun.value)**2  # here R1 is in solR
			    
			    if False:  plt.plot(model_wl1, factor1 * model_spectrum_star1,c='r');  plt.title(str(R1));   plt.show();   plt.close()
			    
			    spec = factor1 * model_spectrum_star1 *  1E23 * np.pi/D**2 # was in erg/cm^2/s/Hz, putting into Jy
			    spec *= extinction_law.extinguish(model_wl1*u.AA, Ebv=red)
			
			if extraflux!=0:   return model_wl1, spec + np.interp(model_wl1, extraflux[0], extraflux[1])
			else:   return model_wl1, spec
			
		
			
		else:  #  this is a place holder in case I want to do fitting R^2/D^2 one day with no parallax information at all
			model_wl1, model_spectrum_star1 = Fit_phot.return_model_spectrum_subdwarf(wl_all1_N, min_wl, max_wl, Grav1_N, flux1_N, Teff1_N, HoverHe1_N, T1, logg1, HoverHe1)
			
			atype, mcmc_Rsquared_over_Dsquared = R1
			
			D=(1000/parallax) *pc.value
			
			R1 = np.sqrt(mcmc_Rsquared_over_Dsquared * D**2)  # here R1 is in m
			
			factor1=4*R1**2
			
			
			if False: plt.plot(model_wl1, factor1 * model_spectrum_star1,c='r');  plt.title(str(R1));   plt.show();   plt.close()
			

			spec = factor1 * model_spectrum_star1 *  1E23 * np.pi/D**2 # was in erg/cm^2/s/Hz, putting into Jy
			spec *= extinction_law.extinguish(model_wl1*u.AA, Ebv=red)
			
			if extraflux!=0:   return model_wl1, spec + np.interp(model_wl1, extraflux[0], extraflux[1])
			else:   return model_wl1, spec
	
	
	
	
	def get_url_CDS(RADec, rad):
		""" lookup photometric data from CDS """
		
		RADec_split = RADec.split(":")
		RADec_new_split=RADec_split[2].split(" ")
		url="http://vizier.u-strasbg.fr/viz-bin/sed?-c="
		url+=RADec_split[0]  +  "%20"  +  RADec_split[1]  +  "%20"  +  RADec_new_split[0]
		if "+" in RADec:
		    url+="%20%2B"
		    url+=RADec_new_split[1][0:]
		elif "-" in RADec:
		    url+="%20"
		    url+=RADec_new_split[1]
		url+="%20"  +  RADec_split[3]  +  "%20"  +  RADec_split[4]
		url+="&-c.rs="  +  str(rad)
		return url



		
	def get_data(url, searchOnline):
		""" get CDS url to lookup and download photometry """
		
		if searchOnline:
			import urllib.request
			print(url)#;   print(url);   print(url);   print(url)
			if not "photSED.vot" in os.listdir(os.getcwd()+"/out"):    urllib.request.urlretrieve(url, "out/photSED.vot")
		
		if "photometry.dat" in os.listdir(os.getcwd()):
		    import pandas as pd
		    df = pd.read_csv("photometry.dat",  sep=r"\s+",  skiprows=2,  names=["flag", "system", "passband", "magnitude", "uncert", "type", "dist", "catalogue"], index_col=False)
            
            
		    sedfilter_list, sedflux_list, sedflux_err_list, sed_wl_list, sedmag_list, sedmag_err_list, sedcat_list = [], [], [], [], [], [], []
		    for i, j, AB_mag, AB_mag_err, _dist, cat in zip(df["system"], df["passband"], df["magnitude"], df["uncert"], df["dist"], df["catalogue"]):
		        if _dist>5: continue
		        name = i + ":" + j
		        if name =="Gaia:G": name = "GAIA/GAIA3:G"
		        elif name =="Gaia:GRP": name = "GAIA/GAIA3:Grp"
		        elif name=="Gaia:GBP": name = "GAIA/GAIA3:Gbp"
		        elif name=="PS1:g": name ="PAN-STARRS/PS1:g"
		        elif name=="PS1:r": name ="PAN-STARRS/PS1:r"
		        elif name=="PS1:i": name ="PAN-STARRS/PS1:i"
		        elif name=="PS1:z": name ="PAN-STARRS/PS1:z"
		        elif name=="PS1:y": name ="PAN-STARRS/PS1:y"
		        elif name=="2MASS:K": name ="2MASS:Ks"
		        sedfilter_list.append(name)
                
                
		        sed_wl_list.append("fill")
		        sedmag_list.append(AB_mag)
		        sedmag_err_list.append(AB_mag_err)
		        sedcat_list.append(cat)
                
		    sed_wl = np.asarray(sed_wl_list)
		    sedfilter = np.asarray(sedfilter_list)
		    catalogue = np.asarray(sedcat_list)
		    sedmag_list = np.asarray(sedmag_list)
		    sedmag_err_list = np.asarray(sedmag_err_list)
		    
		    sed_wl = sed_wl[~(np.isnan(sedmag_err_list) | np.isinf(sedmag_err_list)  | (sedmag_err_list<0))]
		    sedfilter = sedfilter[~(np.isnan(sedmag_err_list) | np.isinf(sedmag_err_list)  | (sedmag_err_list<0))]
		    catalogue = catalogue[~(np.isnan(sedmag_err_list) | np.isinf(sedmag_err_list)  | (sedmag_err_list<0))]
		    sedmag_list = sedmag_list[~(np.isnan(sedmag_err_list) | np.isinf(sedmag_err_list)  | (sedmag_err_list<0))]
		    sedmag_err_list = sedmag_err_list[~(np.isnan(sedmag_err_list) | np.isinf(sedmag_err_list)  | (sedmag_err_list<0))]
		    
		    
		    sedflux=10**(23-(sedmag_list+48.594)/2.5)  #  erg/cm2/s/Hz
		    sedfluxe=np.sqrt(  ((-(0.9210340371976184*10**((sedmag_list+243/5)*-0.4+23)))*sedmag_err_list)**2   )
                
		    
		    
		    
		    
		    
		else:
		    from astropy.io.votable import parse
		    votab = parse("out/photSED.vot")
		
		
		    for table in votab.iter_tables():
			    data = table.array
			    #print(data)
			    catalogue=(data["_tabname"])
			    ra=(data["_RAJ2000"])
			    dec=(data["_DEJ2000"])
			    sedfreq=data["sed_freq"]
			    sedflux=data["sed_flux"]
			    sedfluxe=data["sed_eflux"]
			    sedfilter=data["sed_filter"]
			
		
		    sed_wl = 299792458/sedfreq  # c/f to get wl
		
		#plt.scatter(sed_wl, sedflux, c='r');  plt.show();  plt.clf()
		
		return sedfilter, sed_wl, sedflux, sedfluxe, catalogue
	
	
	
	@njit
	def norm_fit(x, y, sigma):
	    """
	    Weighted linear fit through origin:
	        y = a * x
	    Returns norm where y = x / norm
	    
	    Parameters
	    ----------
	    x : 1D array
	    y : 1D array
	    sigma : 1D array
	        Uncertainties on y
	    """
	    
	    w = 1.0 / (sigma * sigma)
	    
	    sum_wxx = np.sum(w * x * x)
	    sum_wxy = np.sum(w * x * y)
	    
	    a = sum_wxy / sum_wxx
	    norm = 1.0 / a
	    return norm
	
	
	
	
	def process_photometry_in_each_pb(model_wl, model_flux, filters, sed_wl, sedflux, sedfluxe, filter_dict, plot_solution=False, theminww_plot=1000, themaxww_plot=10000, specStar1=None, specStar2=None, single_or_double="double", return_points_for_phot_model=False, ignore_absolute_flux_phot=False, need_air_to_vac_conversion=False, silence_print=False):
		""" integrate the model spectrum in each passband and compute chisq compared with the observed data """
		
		#### integrate the model over the transmission filter. If I find photometry from a space based satellite, convert air to vacuum wavelengths.		
		list_wl_bpass, list_flux_bpass, list_flux_sed, list_fluxe = [], [], [], []
		for cnt, filt in enumerate(filters):
			try:
				filter_wl, filter_transmission = filter_dict[filt][0]
				
				
				#maskfilt_gr_0=(filter_transmission>=0)
				#filter_wl=filter_wl[maskfilt_gr_0];    filter_transmission=filter_transmission[maskfilt_gr_0]
				
				
				i_lo = np.searchsorted(model_wl, filter_wl[0], side='left')
				i_hi = np.searchsorted(model_wl, filter_wl[-1], side='right')
				
				input_wl = model_wl[i_lo:i_hi]
				input_flux = model_flux[i_lo:i_hi]
				
				#mask_filt = (model_wl>=np.amin(filter_wl))  &  (model_wl<=np.amax(filter_wl))
				#input_wl = model_wl[mask_filt];    input_flux = model_flux[mask_filt]
				
				if need_air_to_vac_conversion:
				    if "gaia" in filt.lower() or "galex" in filt.lower() or "wise" in filt.lower():
					    input_wl = Fit_phot.air_wl_to_vacuum_wl2(input_wl)

				filter_transmission_on_model_grid = np.interp(input_wl, filter_wl, filter_transmission)
				
				
				if filter_dict[filt][2] == "ENERGY":
					flux_in_the_bandpass = integrate.simpson(filter_transmission_on_model_grid * input_flux, x=input_wl, dx=0.2)   /   integrate.simpson(filter_transmission_on_model_grid, x=input_wl, dx=0.2)
				elif filter_dict[filt][2] == "PHOTON":
					flux_in_the_bandpass = integrate.simpson(filter_transmission_on_model_grid * input_flux * input_wl, x=input_wl, dx=0.2)   /   integrate.simpson(filter_transmission_on_model_grid * input_wl, x=input_wl, dx=0.2)
				else: raise ValueError
				
				
				list_wl_bpass.append(sed_wl[cnt]);   list_flux_bpass.append(flux_in_the_bandpass);    list_flux_sed.append(sedflux[cnt]);    list_fluxe.append(sedfluxe[cnt])
				
			except Exception as e: None

		
		list_wl_bpass, list_flux_bpass, list_flux_sed, list_fluxe = np.asarray(list_wl_bpass), np.asarray(list_flux_bpass), np.asarray(list_flux_sed), np.asarray(list_fluxe)

		if ignore_absolute_flux_phot:
		    # from scipy.optimize import curve_fit
			#def func_norm(x,norm):
			#	return x/norm
			#guessed_multiplier  =  np.amax(model_flux) / np.amax(sedflux)
			#norm, pcov = curve_fit(func_norm, list_flux_bpass, list_flux_sed, sigma=list_fluxe, p0=[guessed_multiplier])
			#norm=float(norm[0])
			
			norm = Fit_phot.norm_fit(list_flux_bpass, list_flux_sed, list_fluxe)
			
			list_flux_sed*=norm
			list_fluxe*=norm
			
			if plot_solution==True:
				import matplotlib.pyplot as plt
				plt.clf()
				fig, (ax, ax2) = plt.subplots(2, gridspec_kw={'height_ratios': [3, 1]})
				ax.plot(model_wl, model_flux,c='g', label="model fit")
				if single_or_double=="double":
					ax.plot(model_wl, specStar1,c='grey', ls='--', label="star1 fit")
					ax.plot(model_wl, specStar2,c='k', ls='--', label="star2 fit")
				ax.scatter(list_wl_bpass, list_flux_bpass, c='r', label='integrated flux')
				ax.errorbar(list_wl_bpass, list_flux_sed, yerr=list_fluxe, fmt='.b', label='cds data')
				ax2.errorbar(list_wl_bpass, list_flux_bpass - list_flux_sed, yerr=list_fluxe, fmt='.b')
				ax2.axhline(0,ls='--',c='grey')
				ax.set_ylabel("Flux")
				ax2.set_ylabel("Flux")
				ax.legend()#;  ax2.legend()
				ax.set_xlim(theminww_plot, themaxww_plot)
				ax2.set_xlim(theminww_plot, themaxww_plot)
				if themaxww_plot<20000: ax.set_xscale("linear"); ax2.set_xscale("linear"); ax2.set_xlabel("Wavelength [AA]")
				else: ax.set_xscale("log"); ax2.set_xscale("log"); ax2.set_xlabel("log10( Wavelength [AA] )")
				plt.savefig(os.getcwd()+"/out/photometric_fit.png")
				plt.clf();  plt.close()
			
			#chisq=-0.5*np.sum(np.square((list_flux_bpass/norm - list_flux_sed)   /    (list_fluxe/norm)))
		
		
		
		chisq=-0.5*np.sum(np.square((list_flux_bpass - list_flux_sed)   /    list_fluxe))
		
		
		if np.isnan(chisq):
			for z,zz,zzz in zip(filters,list_flux_sed, list_fluxe):
				if not silence_print:
				    print(z,zz, zzz)
			raise ValueError("Issue with chisq calculation for photometric SED fitting. Likely that one of the errors are nans/0. I have printed all filters with the flux and fluxerr above.")
		
		
		plot_fancy=False
		if plot_solution==True and plot_fancy==False:
			import matplotlib.pyplot as plt
			plt.clf()
			fig, (ax, ax2) = plt.subplots(2, gridspec_kw={'height_ratios': [3, 1]})
			ax.plot(model_wl, model_flux,c='k', label="model fit")
			if single_or_double=="double":
				ax.plot(model_wl, specStar1,c='g', ls='--', label="star1 fit");
				ax.plot(model_wl, specStar2,c='r', ls='--', label="star2 fit")
			ax.scatter(list_wl_bpass, list_flux_bpass, c='orange', label='integrated flux',linewidths=2)
			ax.errorbar(list_wl_bpass, list_flux_sed, yerr=list_fluxe, fmt='.b', label='cds data')
			ax2.errorbar(list_wl_bpass, list_flux_bpass - list_flux_sed, yerr=list_fluxe, fmt='.b')
			ax2.axhline(0,ls='--',c='grey')
			ax2.set_xlabel("Wavelength [AA]")
			ax.set_ylabel("Flux");   ax2.set_ylabel("Flux")
			ax.legend(loc='lower right')#;  ax2.legend()
			ax.set_xlim(theminww_plot, themaxww_plot);   ax2.set_xlim(theminww_plot, themaxww_plot)
			ax.set_title(chisq)
			plt.savefig(os.getcwd()+"/out/photometric_fit.png")
			np.savetxt("out/Fitted_Photometry.dat", np.array([list_wl_bpass, list_flux_bpass]).T)
			#plt.show()
			plt.clf();   plt.close()
		elif plot_solution==True and plot_fancy==True:
			import matplotlib.pyplot as plt
			np.savetxt("out/Fitted_Photometry.dat", np.array([list_wl_bpass, list_flux_bpass]).T)
			matplotlib.rcParams['text.usetex'] = True
			matplotlib.rcParams['mathtext.fontset'] = 'stix'
			matplotlib.rcParams['font.family'] = 'STIXGeneral'
			matplotlib.rcParams['pdf.fonttype'] = 42
			matplotlib.rcParams['ps.fonttype'] = 42
			plt.rcParams["xtick.direction"] = "in"
			plt.rcParams["ytick.direction"] = "in"
			plt.rcParams['xtick.top'] = True
			plt.rcParams['ytick.right'] = True
			matplotlib.rcParams["savefig.dpi"] = 100
			matplotlib.rcParams["font.size"] = 14
			plt.rcParams['xtick.minor.visible'] = True
			plt.rcParams['ytick.minor.visible'] = True
 
			try: os.mkdir("out/forPlotting")
			except: None
			
			plt.clf()
			fig, (ax, ax2) = plt.subplots(2, gridspec_kw={'height_ratios':[4.5,1]}, sharex=True)
			fig.subplots_adjust(hspace=0.08)
			#ax.plot(model_wl, model_flux/1E-15,c='k', label="model fit")
			ax.plot(model_wl, model_flux*1000,c='k', label="model fit")
			np.savetxt("out/forPlotting/photometry_combined.dat", np.array([model_wl, model_flux*1000]).T)
			
			
			if single_or_double=="double":
				#ax.plot(model_wl, specStar1/1E-15,c='g', ls='--', label="star1 fit");   ax.plot(model_wl, specStar2/1E-15,c='r', ls='--', label="star2 fit")
				ax.plot(model_wl, specStar1*1000,c='g', ls='--', label="star1 fit")
				ax.plot(model_wl, specStar2*1000,c='r', ls='--', label="star2 fit")
				np.savetxt("out/forPlotting/fit_photometry_star1.dat", np.array([model_wl, specStar1*1000]).T)
				np.savetxt("out/forPlotting/fit_photometry_star2.dat", np.array([model_wl, specStar2*1000]).T)
				
			#ax.scatter(list_wl_bpass, list_flux_bpass/1E-15, marker="x", c='orange', label='integrated flux',linewidths=2)
			#ax.errorbar(list_wl_bpass, list_flux_sed/1E-15, yerr=list_fluxe/1E-15, fmt='.k', label='cds data')
			ax.scatter(list_wl_bpass, list_flux_bpass*1000, marker="x", c='orange', label='integrated flux',linewidths=2)
			ax.errorbar(list_wl_bpass, list_flux_sed*1000, yerr=list_fluxe*1000, fmt='.k', label='cds data')
			
			np.savetxt("out/forPlotting/photometry_points.dat", np.array([list_wl_bpass, list_flux_bpass*1000, list_flux_sed*1000, list_fluxe*1000]).T, header="wls_bandpass, flux_model, flux_data, fluxerr_data")
			
			
			
			ax2.errorbar(list_wl_bpass, 100*(list_flux_bpass-list_flux_sed)/list_flux_sed, yerr=100*list_fluxe/list_flux_sed, fmt='.k', label='cds data')
			
			np.savetxt("out/forPlotting/photometry_points_residual.dat", np.array([list_wl_bpass, 100*(list_flux_bpass-list_flux_sed)/list_flux_sed, 100*list_fluxe/list_flux_sed]).T, header="wls_bandpass, residual_%f, %f_error")
			
			ax2.axhline(0,ls='--',c='grey')
			ax2.set_xlim(np.amin(model_wl), np.amax(model_wl))
			ax2.set_ylabel(r"\%\,F", labelpad=5)
			ax2val=np.amax(np.abs(100*(list_flux_bpass-list_flux_sed)/list_flux_sed))
			from matplotlib.ticker import MaxNLocator
			ax2.yaxis.set_major_locator(MaxNLocator(integer=True))
			#ax2.set_ylim(np.round(-1.2*ax2val,0), np.round(1.2*ax2val,))
			#ax2.set_yticks([-2,0,2])
			
			
			
			#ax.set_ylabel("Flux [10$^{-15}$ erg\,cm$^{-2}$\,s${-1}$ $A^{-1}$]")
			ax.set_ylabel(r"F$_{\nu}$ [mJy]");   ax2.set_xlabel(r"Wavelength [\AA]")
			#ax.legend(loc='lower right')#;  ax2.legend()
			ax.set_xlim(np.amin(model_wl), np.amax(model_wl));   ax.set_ylim(0,1.05*np.amax(model_flux*1000))
			#ax.set_title(chisq)
			plt.savefig(os.getcwd()+"/out/photometric_fit_fancy.pdf");   #plt.show()
			plt.clf();   plt.close()
			
		
		if ignore_absolute_flux_phot:
		    if return_points_for_phot_model:  return chisq/(len(list_flux_bpass)-1), chisq, list_wl_bpass, list_flux_bpass, list_flux_sed, list_fluxe, norm
		    else:                             return chisq/(len(list_flux_bpass)-1), chisq, norm  # reduced chisq
		else:
		    if return_points_for_phot_model:  return chisq/(len(list_flux_bpass)-1), chisq, list_wl_bpass, list_flux_bpass, list_flux_sed, list_fluxe
		    else:                             return chisq/(len(list_flux_bpass)-1), chisq  # reduced chisq
	
	
