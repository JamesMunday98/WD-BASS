import os, sys, yaml, warnings
from emcee import EnsembleSampler
sys.path.append(os.environ['WD_BASS_INSTALL_DIR']+"/scripts")
from load_All_Models import load_models
from schwimmbad import MPIPool
warnings.filterwarnings('ignore')
import astropy.units as u
from numba import njit
import numpy as np
from numpy import interp, polyfit
from numpy import amin as npamin, amax as npamax, unique as npunique, argwhere as npargwhere, loadtxt as nploadtxt, linspace as nplinspace, pi as np_pi, inf as np_inf, sin as np_sin, square as np_square, sqrt as npsqrt, mean as npmean
from dust_extinction.parameter_averages import G23
ext = G23(Rv=3.1)
#from scipy.ndimage import convolve1d
from scipy.ndimage import correlate1d
minus_npinf = -np.inf

sys_args = sys.argv
sys_arg1 = sys_args[1]
try:  sys_arg2 = sys_args[2]
except: None
arg1_is_photometry_only = sys_arg1 == "photometry_only"


if sys_arg1=="ATM" or arg1_is_photometry_only:
    from mpi4py.MPI import COMM_WORLD
    comm = COMM_WORLD
    rank = comm.Get_rank()
else: rank=1


try:
    with open('example_Config_sgl.yaml') as file:
        config_info = yaml.safe_load(file)
    is_config_info_given = True
except:
    if arg1_is_photometry_only:
        try: 
            first_line = open("photometry.dat").readline()
            first_line_split = first_line.split("    ")
            
            name=first_line_split[0]
            RA=float(first_line_split[1])
            Dec=float(first_line_split[2])
            reddening_Ebv=float(first_line_split[3].replace("meanAV=",""))/3.1
            plax=float(first_line_split[4].replace("parallax=",""))
            plax_unc=float(first_line_split[5].replace("parallax_err=",""))
            _Gmag = first_line_split[6].replace("G_DR4_corr_AB=","")
            _BPmag = first_line_split[7].replace("BP_DR4_corr_AB=","")
            _RPmag = first_line_split[8].replace("RP_DR4_corr_AB=","")
            GaiaDR4_G_Absmag =float(_Gmag.split("pm")[0])
            GaiaDR4_G_Absmag_err =float(_Gmag.split("pm")[1])
            GaiaDR4_BP_Absmag =float(_BPmag.split("pm")[0])
            GaiaDR4_BP_Absmag_err =float(_BPmag.split("pm")[1])
            GaiaDR4_RP_Absmag =float(_RPmag.split("pm")[0])
            GaiaDR4_RP_Absmag_err =float(_RPmag.split("pm")[1])
            
            
            is_config_info_given = False
            fit_phot_SED = True
            starType1="DA"
            expected_Gmag=18
            nwalkers, burnin, nsteps = 100, 100, 100
            plot_corner=True
            forced_Scaling="WD"
            forced_teff1, forced_logg1, forced_HoverHe1 = 0, 0, 0
            p0T1=[5000,20000]
            p0logg1=[7,9]
            if "WDJ002434.69+041311.50" in os.getcwd():
                p0T1=[5500,8000]
                p0logg1=[7.5,9]
            elif "WDJ004025.89+305718.20" in os.getcwd():
                p0T1=[10000,20000]
            elif "WDJ020835.48-372232.67" in os.getcwd():
                p0T1=[5000,12000]
            elif "WDJ020915.51+380425.92" in os.getcwd():
                p0T1=[12000,18000]
                p0logg1=[7.5,8.5]
            elif "WDJ021959.94+034237.27" in os.getcwd():
                p0T1=[10000,20000]
            elif "WDJ023108.93-634609.34" in os.getcwd():
                p0T1=[5000,15000]
            elif "WDJ060042.75-293041.36" in os.getcwd():
                p0T1=[5000,11000]
                p0logg1=[7.3,9]
            elif "WDJ062716.80+042434.55" in os.getcwd():
                p0T1=[10000,20000]
            elif "WDJ065911.55+623902.35" in os.getcwd():
                p0T1=[7500,15000]
                p0logg1=[7,8.5]
            elif "WDJ075526.83-065359.18" in os.getcwd():
                p0T1=[6000,11000]
                p0logg1=[7,8.25]
            elif "WDJ083938.29-525145.90" in os.getcwd():
                p0T1=[5250,10000]
            elif "WDJ103912.88+173913.08" in os.getcwd():
                p0T1=[5000,9000]
                p0logg1=[7,8.5]
            elif "WDJ110134.70-401502.48" in os.getcwd():
                p0T1=[8000,16000]
                p0logg1=[7,8.5]
            elif "WDJ113841.85-241423.43" in os.getcwd():
                p0T1=[12000,18000]
                p0logg1=[7.5,9]
            elif "WDJ121754.98+040321.35" in os.getcwd():
                p0T1=[4750,6500]
                p0logg1=[7,8.25]
            elif "WDJ122903.78-555557.40" in os.getcwd():
                p0T1=[5000,11000]
                p0logg1=[7.5,9]
            elif "WDJ161239.12+091548.77" in os.getcwd():
                p0T1=[20500,28000]
                p0logg1=[7.5,8.4]
            elif "WDJ181519.65+302306.75" in os.getcwd():
                p0T1=[7000,11000]
                p0logg1=[7,8.4]
            elif "WDJ185807.80-701322.31" in os.getcwd():
                p0T1=[6500,11000]
                p0logg1=[7,8]
            elif "WDJ210552.18-471822.94" in os.getcwd():
                p0T1=[5000,20000]
                p0logg1=[7,9]
            elif "WDJ234817.90+164717.14" in os.getcwd():
                p0T1=[14000,21000]
                p0logg1=[7,8]
            elif "WDJ235717.94+394738.61" in os.getcwd():
                p0T1=[5000,8000]
                p0logg1=[7.75,8.75]
            elif "WDJ161520.88-641426.62" in os.getcwd():
                p0T1=[5000,12000]
                p0logg1=[7.5,9]
            elif "WDJ183527.59+100717.01" in os.getcwd():
                p0T1=[7000,11000]
                p0logg1=[7.8,9]
            elif "WDJ081902.05+355935.11" in os.getcwd():
                p0T1=[5000,15000]
            elif "WDJ202107.06-404225.35" in os.getcwd():
                p0T1=[5000,10000]
            elif "None" in os.getcwd():
                p0T1=[4500,7000]
            
            
            use_forced_orbit=False
            force_CO_MTR=False
            plot_fancy=True
            plot_burnin=False
        except: raise ValueError("No example_Config_sgl.yaml  or  photometry.dat  given")

speed_of_light = 2.99792458E5

if is_config_info_given:
    spectra_source_type = config_info["spectra_source_type"]
    if spectra_source_type!="wl_flux_fluxerr" and spectra_source_type!="Xshooter": raise ValueError("spectra_source_type is not recognised in the config file")
    input_files = np.asarray(config_info["spectraHa"])
    reference_wl = np.asarray(config_info["refwave"])
    modelHa = np.asarray(config_info["modelHa"])
    normaliseHa_all = np.asarray(config_info["normaliseHa"])
    cut_Ha_all = np.asarray(config_info["cut_Ha_max"])
    resolutions = np.asarray(config_info["resolutions"])
    #resolutions*=2;   print("WARNING WARNING resolution doubled")
    share_rv = np.asarray(config_info["share_rv"])
    starType1 = config_info["starType"][0]
    if starType1=="DBA": from scipy.interpolate import griddata
    RV_boundaries1 = np.asarray(config_info["RV_boundaries1"])
    HJD_values = np.asarray(config_info["HJD_Values"])
    forced_teff1 = np.asarray(config_info["forced_teff"])
    forced_logg1 = np.asarray(config_info["forced_logg"])
    forced_HoverHe1 = np.asarray(config_info["forced_HoverHe"])
    plot_corner=config_info["plot_corner"]
    plot_fancy=False


    forced_Scaling=config_info["forced_scaling"][0]
    if forced_Scaling!=False and (forced_Scaling!="WD" and forced_Scaling!="sd" and forced_Scaling!="ELM"): forced_Scaling=float(forced_Scaling)
    forced_ephemeris=np.asarray(config_info["forced_ephemeris"]) # expects False or [T0, P0]
    if forced_ephemeris[0]==False:  forced_ephemeris=forced_ephemeris[0];  forced_T0=None;  forced_P0=None
    else: forced_T0=float(forced_ephemeris[0]);  forced_P0=float(forced_ephemeris[1])
    if forced_ephemeris!=False:
        forced_K1=config_info["forced_K1"][0]
        if not forced_K1==False and not forced_K1=="Fit":  forced_K1=float(forced_K1)
        p0K1 = np.array(config_info["K1_boundaries"], dtype=float)
        forced_Vgamma1=config_info["forced_Vgamma1"][0]
        if not forced_Vgamma1=="Fit":  forced_Vgamma1=float(forced_Vgamma1)
        p0Vgamma1 = np.array(config_info["Vgamma1_boundaries"], dtype=float)
    else:
        forced_K1, forced_Vgamma1 = False, False
        p0K1, p0Vgamma1 = [-300,300], [-100,100]
    plot_fit=np.asarray(config_info["plot_fit"])
    fit_phot_SED=bool(config_info["fit_phot_SED"])


    RA=config_info["RA"]
    Dec=config_info["Dec"]
    try: high_RV_amp=bool(config_info["high_RV_amp"])
    except: high_RV_amp=False
    try: force_CO_MTR=bool(config_info["force_CO_MTR"])
    except: force_CO_MTR=False
    
    
    
    try:  reddening_Ebv=float(config_info["reddening_Ebv"])
    except: 
        if os.environ['WD_BASS_INSTALL_DIR'] == "/home/james/python_scripts_path/dwd_fit_package/" and config_info["reddening_Ebv"]=="XX": reddening_Ebv=0
        reddening_Ebv=config_info["reddening_Ebv"]

    expected_Gmag=config_info["expected_Gmag"]
    nwalkers=config_info["nwalkers"]
    burnin=config_info["nburnin"]
    nsteps=config_info["nsteps"]
    
    

    if config_info["plot_phot_spectrum"]==False and plot_fit[0]==False:
	    import matplotlib
	    #matplotlib.use("Agg")  # non-interactive backend for speed
import matplotlib.pyplot as plt



if fit_phot_SED:
    from importable_MTR_function import get_MTR, get_MTR_DB, get_MR
    from Fit_Photometric_SED import Fit_phot
    try: ignore_absolute_flux_phot = config_info["ignore_absolute_flux_phot"]
    except: ignore_absolute_flux_phot=False
if arg1_is_photometry_only and not fit_phot_SED:
    raise ValueError("Must set 'fit_phot_SED: True' in yaml file")









if len(sys_args)>2 and "one_by_oneMCMC" in sys_arg2:
    with open("out/result.out") as resultfile:
        result_lines = resultfile.readlines()
        for iii, lll in enumerate(result_lines):
            if starType1.startswith("D") or starType1.startswith("sd") or starType1=="ELM":
                if "Teff1:" in lll:       
                    T1_med=float(result_lines[iii+1].split("\t")[0])
                    if forced_teff1==0:      forced_teff1=[T1_med]
                elif "Logg1:" in lll:
                    logg1_med=float(result_lines[iii+1].split("\t")[0])
                    if forced_logg1==0:      forced_logg1=[logg1_med]
                elif "H/He1:" in lll:
                    HoverHe1_med=float(result_lines[iii+1].split("\t")[0])
                    if forced_HoverHe1==0:   forced_HoverHe1=[HoverHe1_med]
                elif "Scaling:" in lll:
                    Scaling=float(result_lines[iii+1].split("\t")[0])
                    if forced_Scaling==False: forced_Scaling=[Scaling]
            else:
                if "A1_1:" in lll:        A1_1_med=float(result_lines[iii+1].split("\t")[0])
                elif "sig1_1:" in lll:    sig1_1_med=float(result_lines[iii+1].split("\t")[0])
                elif "A1_2:" in lll:      A1_2_med=float(result_lines[iii+1].split("\t")[0])
                elif "sig1_2:" in lll:    sig1_2_med=float(result_lines[iii+1].split("\t")[0])
    
    fit_phot_SED=False
    




## gaussian/lorentzian things
if "GG" in starType1 or "LL" in starType1 or "GL" in starType1:
    try:  
        A1_1_boundaries = np.asarray([config_info["A1_1_boundaries"]])[0]
        A1_2_boundaries = np.asarray([config_info["A1_2_boundaries"]])[0]
        sigma1_1_boundaries = np.asarray([config_info["sigma1_1_boundaries"]])[0]
        sigma1_2_boundaries = np.asarray([config_info["sigma1_2_boundaries"]])[0]
    except: raise ValueError("Missing boundaries for star1: A1_1_boundaries/sigma1_1_boundaries/A1_2_boundaries/sigma1_2_boundaries")


if starType1=="quadLorentz":
    try:  
        A1_1_boundaries = np.asarray([config_info["A1_1_boundaries"]])[0]
        sigma1_1_boundaries = np.asarray([config_info["sigma1_1_boundaries"]])[0]
    except: raise ValueError("Missing boundaries for star1: A1_1_boundaries/sigma1_1_boundaries")





if reddening_Ebv=="lookup" or fit_phot_SED:
	from miscAstro import miscAstro
	if type(RA)==str and type(Dec)==str:  RAdeg, Decdeg= miscAstro.ra_dec_hr_to_deg(RA,Dec)
	elif type(RA)==float and type(Dec)==float:  RAdeg, Decdeg= RA, Dec;  RA, Dec = miscAstro.ra_dec_deg_to_hr(RAdeg,Decdeg)
	else: print(type(RA), type(Dec));  raise ValueError





if reddening_Ebv=="lookup":
    try:
        star_plx=float(np.asarray(config_info["parallax"])) # in mas
        star_e_plx=float(np.asarray(config_info["parallax_uncertainty"])) # in mas
    except:
        from checkLocalStars import checkLocalStars
        RAdeg, Decdeg, star_mag, star_plx, star_e_plx, warning = checkLocalStars.find_star_in_gaia_edr3(RAdeg, Decdeg, 10, predicted_Gmag=expected_Gmag)
        #print(star_mag.value[0], star_plx.value[0], star_e_plx.value[0], warning)
    from astropy.coordinates import SkyCoord
    c = SkyCoord(ra=RAdeg*u.degree, dec=Decdeg*u.degree, frame='icrs')
    gal_coords= c.galactic
    gal_l=gal_coords.l.value; gal_b=gal_coords.b.value
    
    #complete_with_stilism("Stilism.csv")
    url = "http://stilism.obspm.fr/reddening?frame=galactic&vlong={}&ulong=deg&vlat={}&ulat=deg&distance={}"
    import requests
    from io import StringIO
    import pandas as pd
    res = requests.get(url.format(gal_l, gal_b, 1000/star_plx), allow_redirects=True)
    files = StringIO(res.content.decode("utf-8"))
    dfstilism = pd.read_csv(files)
    dist_stilism = dfstilism["distance[pc]"][0]
    red_stilism = dfstilism["reddening[mag]"][0]
    dist_uncstilism = dfstilism["distance_uncertainty[pc]"][0]
    red_unc_min = dfstilism["reddening_uncertainty_min[mag]"][0]
    red_unc_max = dfstilism["reddening_uncertainty_max[mag]"][0]
    
    reddening_Ebv=red_stilism
else:
    try: float(reddening_Ebv)
    except Exception as e: print(e); reddening_Ebv=0

if not arg1_is_photometry_only:
    from astropy.convolution import Gaussian1DKernel#, convolve
    try:  sigma_clip=np.asarray(config_info["sigma_clip"])
    except: sigma_clip=np.full((len(modelHa),),-1)

if is_config_info_given:
    try: plot_burnin=config_info["plot_burnin"]
    except: plot_burnin=False

if plot_burnin or plot_corner:
    from corner import corner

try: want_gaiadr3=np.asarray(config_info["want_gaiadr3"])
except: want_gaiadr3=True
if fit_phot_SED:
    try:
        if is_config_info_given:
            plax=float(np.asarray(config_info["parallax"])) # in mas
            plax_unc=float(np.asarray(config_info["parallax_uncertainty"])) # in mas
        found_parallax=True
    except:
        from checkLocalStars import checkLocalStars
        RAdeg, Decdeg, star_mag, star_plx, star_e_plx, warning = checkLocalStars.find_star_in_gaia_edr3(RAdeg, Decdeg, 10, predicted_Gmag=expected_Gmag)
        try: star_mag, plax, plax_unc = star_mag.value, star_plx.value, star_e_plx.value
        except: star_mag, plax, plax_unc = star_mag, star_plx, star_e_plx
        
        try: 
            float(plax); found_parallax=True
        except: found_parallax=False
    try:  phot_min_val=float(np.asarray(config_info["phot_min_val"]))
    except: phot_min_val=0
    try:  want_wise1=np.asarray(config_info["want_wise1"])
    except: want_wise1=False
    try:  want_wise2=np.asarray(config_info["want_wise2"])
    except: want_wise2=False
    try:  want_2mass=np.asarray(config_info["want_2mass"])
    except: want_2mass=False
    try: ignore_filt = np.asarray(config_info["ignore_filt"])
    except: ignore_filt = []
    try: want_galex = np.asarray(config_info["want_galex"])
    except: want_galex=False
        
else: found_parallax=False



if sys_arg1=="ATM":

    file_ignore=np.asarray([config_info["file_ignore"]])[0]
    

    if len(file_ignore) > 0:  dowhile=True
    else: dowhile=False
    
    
    if len(sys_args)==4 and "one_by_oneMCMC" in sys_arg2:
        list_indexes=[]
        for i in range(len(share_rv)):
            list_indexes.append(i)
        list_indexes=np.asarray(list_indexes)
        

    while dowhile:
        stopwhile=True
        original_input_files = input_files
        original_share_rv = share_rv
        for aaaa in file_ignore:
            try:
                original_file_index = npargwhere(original_input_files==aaaa)[0][0]
            except: raise ValueError(aaaa)
            for zcnt, aaa_sharerv in enumerate(original_share_rv):
                if aaa_sharerv>=original_file_index:
                    share_rv[zcnt]-=1
                
                if aaa_sharerv>=original_file_index and len(sys_args)==4 and "one_by_oneMCMC" in sys_arg2:    list_indexes[zcnt]-=1
            
            
            #print(len(normaliseHa_all),len(cut_Ha_all),len(resolutions),len(reference_wl),len(RV_boundaries1),len(RV_boundaries2), len(HJD_values), len(input_files))
            mask_ignore_files = input_files!=aaaa
            modelHa = modelHa[mask_ignore_files]
            normaliseHa_all=normaliseHa_all[mask_ignore_files]
            cut_Ha_all=cut_Ha_all[mask_ignore_files]
            resolutions=resolutions[mask_ignore_files]
            reference_wl=reference_wl[mask_ignore_files]
            share_rv=share_rv[mask_ignore_files]
            RV_boundaries1=RV_boundaries1[mask_ignore_files]
            HJD_values=HJD_values[mask_ignore_files]
            input_files=input_files[mask_ignore_files]
            sigma_clip=sigma_clip[mask_ignore_files]
            if len(sys_args)==4 and "one_by_oneMCMC" in sys_arg2:
                list_indexes=list_indexes[mask_ignore_files]
                removed_minus1_pos = npargwhere(mask_ignore_files==False)[0][0]
                list_indexes[removed_minus1_pos:]-=1
            
            file_ignore_mask=file_ignore!=aaaa
            file_ignore=file_ignore[file_ignore_mask]
            
            
            stopwhile=False
            break
        if stopwhile: dowhile=False
        
    
    if len(sys_args)==4 and "one_by_oneMCMC" in sys_arg2:
        wanted_index = (share_rv==int(sys_args[3])) | (list_indexes==int(sys_args[3]))
        modelHa = modelHa[wanted_index]
        normaliseHa_all=normaliseHa_all[wanted_index]
        cut_Ha_all=cut_Ha_all[wanted_index]
        resolutions=resolutions[wanted_index]
        reference_wl=reference_wl[wanted_index]
        share_rv=share_rv[wanted_index]
        RV_boundaries1=RV_boundaries1[wanted_index]
        HJD_values=HJD_values[wanted_index]
        input_files=input_files[wanted_index]
        sigma_clip=sigma_clip[wanted_index]


if len(sys_args)==4 and "one_by_oneMCMC" in sys_arg2:
    while True:
        if npamin(share_rv[share_rv!=-1])!=0:   share_rv[share_rv!=-1]-=1
        else:   break

if not arg1_is_photometry_only:
    if len(share_rv)==0:
        print("No RVs passed. Exiting script")
        sys.exit()
    
    
    

if fit_phot_SED:
    from miscAstro import miscAstro
    if (type(RA)==str and type(Dec)==str) or (type(RA)==np.str_ and type(Dec)==np.str_):  RAdeg, Decdeg= miscAstro.ra_dec_hr_to_deg(RA,Dec)
    elif type(RA)==float and type(Dec)==float:  RAdeg, Decdeg= RA, Dec;  RA, Dec = miscAstro.ra_dec_deg_to_hr(RAdeg,Decdeg)
    else: print(type(RA), type(Dec));  raise ValueError
    #checkLocalStars.find_star_in_gaia_edr3(RAdeg, Decdeg, 5, predicted_Gmag=expected_Gmag)


if (starType1 != "DA" and starType1 != "DBA" and starType1!="DB") and forced_Scaling == "WD" and fit_phot_SED:   raise ValueError("WD scaling only allowed for DA stars")
if is_config_info_given:
    if (forced_ephemeris!=False and not (forced_K1=="Fit" or isinstance(forced_K1, float) or forced_Vgamma1=="Fit" or isinstance(forced_Vgamma1, float))):  raise ValueError("Error - knowing the ephemeris and not fitting or knowing any K or Vgamma is weird. Not allowed")
    if (forced_K1==False and forced_Vgamma1=="Fit"):  raise ValueError("Can't fit Vgamma with K free")
    
    
    if rank==1:
	    print("Processing :   ", len(input_files), "   spectra")
	    for afi, aha, anorm, acut in zip(input_files, modelHa, normaliseHa_all, cut_Ha_all):
	        print(afi, aha, anorm, acut)



    if not (len(input_files)==len(reference_wl)==len(normaliseHa_all)==len(cut_Ha_all)==len(resolutions)==len(share_rv)==len(RV_boundaries1)==len(sigma_clip)==len(HJD_values)):
        print("ALERT");  print("ALERT"); print("ALERT"); print("ALERT"); print("ALERT")
        print("Mismatch of length of required arrays")
        print("input_files", len(input_files));  print("reference_wl", len(reference_wl))
        print("normaliseHa", len(normaliseHa_all));  print("cut_Ha_all", len(cut_Ha_all))
        print("resolutions", len(resolutions));  print("share_rv", len(share_rv))
        print("RV_boundaries1", len(RV_boundaries1))
        print("HJD_values", len(HJD_values))
        print("sigma_clip", len(sigma_clip))
        raise ValueError

try: os.mkdir("out")
except: None

theminww_loadgrid, themaxww_loadgrid=1,1500000
if fit_phot_SED:
    filterdir=os.environ['WD_BASS_INSTALL_DIR']+"/Filters"
    filter_dict = {"GAIA/GAIA3:Grp":np.array([nploadtxt(filterdir+"/GAIA_GAIA3.Grp.dat",unpack=True), 7619.96, "PHOTON"], dtype=object),
        "GAIA/GAIA3:Gbp":np.array([nploadtxt(filterdir+"/GAIA_GAIA3.Gbp.dat",unpack=True), 5035.75, "PHOTON"], dtype=object), 
        "GAIA/GAIA3:G": np.array([nploadtxt(filterdir+"/GAIA_GAIA3.G.dat",unpack=True), 5823.17, "PHOTON"], dtype=object),
        "GAIA/GAIA4:Grp":np.array([nploadtxt(filterdir+"/GAIA_GAIA4.Grp.dat",unpack=True), 7634.98, "PHOTON"], dtype=object),
        "GAIA/GAIA4:Gbp":np.array([nploadtxt(filterdir+"/GAIA_GAIA4.Gbp.dat",unpack=True), 5036.98, "PHOTON"], dtype=object), 
        "GAIA/GAIA4:G": np.array([nploadtxt(filterdir+"/GAIA_GAIA4.G.dat",unpack=True), 5823.17, "PHOTON"], dtype=object),
        "SDSS:z": np.array([nploadtxt(filterdir+"/SLOAN_SDSS.z.dat",unpack=True), 8922.78, "PHOTON"], dtype=object),
        "SDSS:i": np.array([nploadtxt(filterdir+"/SLOAN_SDSS.i.dat",unpack=True), 7457.89, "PHOTON"], dtype=object),
        "SDSS:r": np.array([nploadtxt(filterdir+"/SLOAN_SDSS.r.dat",unpack=True), 6141.12, "PHOTON"], dtype=object),
        "SDSS:g": np.array([nploadtxt(filterdir+"/SLOAN_SDSS.g.dat",unpack=True), 4671.78, "PHOTON"], dtype=object),
        "SDSS:u": np.array([nploadtxt(filterdir+"/SLOAN_SDSS.u.dat",unpack=True), 3608.04, "PHOTON"], dtype=object),
        "PAN-STARRS/PS1:y": np.array([nploadtxt(filterdir+"/PAN-STARRS_PS1.y.dat",unpack=True),9613.5, "PHOTON"], dtype=object),
        "PAN-STARRS/PS1:z": np.array([nploadtxt(filterdir+"/PAN-STARRS_PS1.z.dat",unpack=True),8668.5, "PHOTON"], dtype=object),
        "PAN-STARRS/PS1:i": np.array([nploadtxt(filterdir+"/PAN-STARRS_PS1.i.dat",unpack=True), 7503.03, "PHOTON"], dtype=object),
        "PAN-STARRS/PS1:r": np.array([nploadtxt(filterdir+"/PAN-STARRS_PS1.r.dat",unpack=True), 6156.4, "PHOTON"], dtype=object),
        "PAN-STARRS/PS1:g": np.array([nploadtxt(filterdir+"/PAN-STARRS_PS1.g.dat",unpack=True),4810.9, "PHOTON"], dtype=object),
        "Johnson:V": np.array([nploadtxt(filterdir+"/Generic_Johnson.V.dat",unpack=True),5466.1, "ENERGY"], dtype=object),
        #"BarrosU":np.array([nploadtxt(filterdir+"/WHT_ULTRACAM.u.dat",unpack=True), 3481.95, "PHOTON"], dtype=object),
        #"BarrosG":np.array([nploadtxt(filterdir+"/WHT_ULTRACAM.g.dat",unpack=True), 4762.3, "PHOTON"], dtype=object),
        #"BarrosR":np.array([nploadtxt(filterdir+"/WHT_ULTRACAM.r.dat",unpack=True), 6256.2, "PHOTON"], dtype=object),
        #"BarrosI":np.array([nploadtxt(filterdir+"/WHT_ULTRACAM.i.dat",unpack=True), 7585.9, "PHOTON"], dtype=object),
        "HST_F775W":np.array([nploadtxt(filterdir+"/HST_WFC3_UVIS1.F775W.dat",unpack=True), 7612.8, "PHOTON"], dtype=object),
        "HST_F390W":np.array([nploadtxt(filterdir+"/HST_WFC3_UVIS1.F390W.dat",unpack=True), 4022.2, "PHOTON"], dtype=object),
        "HST_F225W":np.array([nploadtxt(filterdir+"/HST_WFC3_UVIS1.F225W.dat",unpack=True), 2372.8, "PHOTON"], dtype=object),
        "XMM-OT:UVW1":np.array([nploadtxt(filterdir+"/XMM_OM.UVW1_filter.dat",unpack=True), 2971.0, "PHOTON"], dtype=object),
        "SWIFT:U":np.array([nploadtxt(filterdir+"/Swift_UVOT.U_trn.dat",unpack=True), 3520.95, "PHOTON"], dtype=object),
        "GALEX:NUV":np.array([nploadtxt(filterdir+"/GALEX_GALEX.NUV.dat",unpack=True), 2303.37, "PHOTON"], dtype=object),
        "GALEX:FUV":np.array([nploadtxt(filterdir+"/GALEX_GALEX.FUV.dat",unpack=True), 1548.85, "PHOTON"], dtype=object),
        "GAIA/GAIA2:Grp":np.array([nploadtxt(filterdir+"/GAIA_GAIA2.Grp.dat",unpack=True), 7592.04, "ENERGY"], dtype=object),
        "GAIA/GAIA2:Gbp":np.array([nploadtxt(filterdir+"/GAIA_GAIA2.Gbp.dat",unpack=True), 5014.05, "ENERGY"], dtype=object), 
        "GAIA/GAIA2:G": np.array([nploadtxt(filterdir+"/GAIA_GAIA2.G.dat",unpack=True), 5838.81, "ENERGY"], dtype=object), 
        "XMM-OT:UVM2": np.array([nploadtxt(filterdir+"/XMM_OM.UVM2_filter.dat",unpack=True), 2329.54, "PHOTON"], dtype=object),
        "XMM-OT:UVW2": np.array([nploadtxt(filterdir+"/XMM_OM.UVW2_filter.dat",unpack=True), 2143.84, "PHOTON"], dtype=object),
        "UVOT:UVW2": np.array([nploadtxt(filterdir+"/XMM_OM.UVW2_filter.dat",unpack=True), 2143.84, "PHOTON"], dtype=object),
        "UVOT:UVW1": np.array([nploadtxt(filterdir+"/XMM_OM.UVW1_filter.dat",unpack=True), 2971.72, "PHOTON"], dtype=object),
        "XMM-OT:U": np.array([nploadtxt(filterdir+"/XMM_OM.U_filter.dat",unpack=True), 3515.73, "PHOTON"], dtype=object),
        "XMM-OT:V": np.array([nploadtxt(filterdir+"/XMM_OM.V_filter.dat",unpack=True), 5437.81, "PHOTON"], dtype=object),
        "Johnson:B": np.array([nploadtxt(filterdir+"/Generic_Johnson.B.dat",unpack=True), 4369.53, "ENERGY"], dtype=object),
        "WISE:W1": np.array([nploadtxt(filterdir+"/WISE_WISE.W1.dat",unpack=True), 33154.27, "ENERGY"], dtype=object),
        "WISE:W2": np.array([nploadtxt(filterdir+"/WISE_WISE.W2.dat",unpack=True), 45644.77, "ENERGY"], dtype=object),
        "WISE:W3": np.array([nploadtxt(filterdir+"/WISE_WISE.W3.dat",unpack=True), 107866.13, "ENERGY"], dtype=object),
        "2MASS:J": np.array([nploadtxt(filterdir+"/2MASS_2MASS.J.dat",unpack=True), 12285.64, "ENERGY"], dtype=object),
        "2MASS:H": np.array([nploadtxt(filterdir+"/2MASS_2MASS.H.dat",unpack=True), 16385.40, "ENERGY"], dtype=object),
        "2MASS:Ks": np.array([nploadtxt(filterdir+"/2MASS_2MASS.Ks.dat",unpack=True), 21521.61, "ENERGY"], dtype=object),
        "OAJ_JPLUS.gSDSS": np.array([nploadtxt(filterdir+"/OAJ_JPLUS.gSDSS.dat",unpack=True), 4748.47, "PHOTON"], dtype=object),
        "OAJ_JPLUS.J0410": np.array([nploadtxt(filterdir+"/OAJ_JPLUS.J0410.dat",unpack=True), 4107.98, "PHOTON"], dtype=object),
        "OAJ_JPLUS.J0861": np.array([nploadtxt(filterdir+"/OAJ_JPLUS.J0861.dat",unpack=True), 8610.16, "PHOTON"], dtype=object),
        "OAJ_JPLUS.iSDSS": np.array([nploadtxt(filterdir+"/OAJ_JPLUS.iSDSS.dat",unpack=True), 7613.86, "PHOTON"], dtype=object),
        "OAJ_JPLUS.J0430": np.array([nploadtxt(filterdir+"/OAJ_JPLUS.J0430.dat",unpack=True), 4298.36, "PHOTON"], dtype=object),
        "OAJ_JPLUS.rSDSS": np.array([nploadtxt(filterdir+"/OAJ_JPLUS.rSDSS.dat",unpack=True), 6206.11, "PHOTON"], dtype=object),
        "OAJ_JPLUS.J0378": np.array([nploadtxt(filterdir+"/OAJ_JPLUS.J0378.dat",unpack=True), 3793.38, "PHOTON"], dtype=object),
        "OAJ_JPLUS.J0515": np.array([nploadtxt(filterdir+"/OAJ_JPLUS.J0515.dat",unpack=True), 5139.67, "PHOTON"], dtype=object),
        "OAJ_JPLUS.uJAVA": np.array([nploadtxt(filterdir+"/OAJ_JPLUS.uJAVA.dat",unpack=True), 3542.20, "PHOTON"], dtype=object),
        "OAJ_JPLUS.u": np.array([nploadtxt(filterdir+"/OAJ_JPLUS.uJAVA.dat",unpack=True), 3542.20, "PHOTON"], dtype=object),
        "OAJ_JPLUS.J0395": np.array([nploadtxt(filterdir+"/OAJ_JPLUS.J0395.dat",unpack=True), 3938.55, "PHOTON"], dtype=object),
        "OAJ_JPLUS.J0660": np.array([nploadtxt(filterdir+"/OAJ_JPLUS.J0660.dat",unpack=True), 6606.67, "PHOTON"], dtype=object),
        "OAJ_JPLUS.zSDSS": np.array([nploadtxt(filterdir+"/OAJ_JPLUS.zSDSS.dat",unpack=True), 8940.28, "PHOTON"], dtype=object),
        "ATLAS_DR4:u": np.array([nploadtxt(filterdir+"/Paranal_OmegaCAM.u_SDSS.dat",unpack=True), 3605.56, "PHOTON"], dtype=object),
        "ATLAS_DR4:g": np.array([nploadtxt(filterdir+"/Paranal_OmegaCAM.g_SDSS.dat",unpack=True), 4678.69, "PHOTON"], dtype=object),
        "ATLAS_DR4:r": np.array([nploadtxt(filterdir+"/Paranal_OmegaCAM.r_SDSS.dat",unpack=True), 6241.29, "PHOTON"], dtype=object),
        "ATLAS_DR4:i": np.array([nploadtxt(filterdir+"/Paranal_OmegaCAM.i_SDSS.dat",unpack=True), 7507.73, "PHOTON"], dtype=object),
        "ATLAS_DR4:z": np.array([nploadtxt(filterdir+"/Paranal_OmegaCAM.z_SDSS.dat",unpack=True), 8881.62, "PHOTON"], dtype=object),
        "SPLUS:J0395": np.array([nploadtxt(filterdir+"/CTIO_S-PLUS.F395.dat",unpack=True), 3940.17, "PHOTON"], dtype=object),
        "SPLUS:J0410": np.array([nploadtxt(filterdir+"/CTIO_S-PLUS.F410.dat",unpack=True), 4094.63, "PHOTON"], dtype=object),
        "SPLUS:J0430": np.array([nploadtxt(filterdir+"/CTIO_S-PLUS.F430.dat",unpack=True), 4286.52, "PHOTON"], dtype=object),
        "SPLUS:J0515": np.array([nploadtxt(filterdir+"/CTIO_S-PLUS.F515.dat",unpack=True), 5131.93, "PHOTON"], dtype=object),
        "SPLUS:J0861": np.array([nploadtxt(filterdir+"/CTIO_S-PLUS.F861.dat",unpack=True), 8607.17, "PHOTON"], dtype=object),
        "SPLUS:u": np.array([nploadtxt(filterdir+"/CTIO_S-PLUS.u.dat",unpack=True), 3542.07, "PHOTON"], dtype=object),
        "SPLUS:g": np.array([nploadtxt(filterdir+"/CTIO_S-PLUS.g.dat",unpack=True), 4715.83, "PHOTON"], dtype=object),
        "SPLUS:r": np.array([nploadtxt(filterdir+"/CTIO_S-PLUS.r.dat",unpack=True), 6202.57, "PHOTON"], dtype=object),
        "SPLUS:i": np.array([nploadtxt(filterdir+"/CTIO_S-PLUS.i.dat",unpack=True), 7627.01, "PHOTON"], dtype=object),
        "SPLUS:z": np.array([nploadtxt(filterdir+"/CTIO_S-PLUS.z.dat",unpack=True), 8913.47, "PHOTON"], dtype=object),
        "SPLUS:J0378": np.array([nploadtxt(filterdir+"/CTIO_S-PLUS.F378.dat",unpack=True), 3783.69, "PHOTON"], dtype=object),
        "SPLUS:J0660": np.array([nploadtxt(filterdir+"/CTIO_S-PLUS.F660.dat",unpack=True), 6616.95, "PHOTON"], dtype=object)
        }
    
    for an_item in filter_dict:
        filter_wl, filter_transmission = filter_dict[an_item][0]
        mask = filter_transmission > 0
        filter_wl, filter_transmission = filter_wl[mask], filter_transmission[mask]
        
        filter_dict[an_item] = np.array([np.array([filter_wl, filter_transmission]), filter_dict[an_item][1], filter_dict[an_item][2]], dtype=object)
        
        #raise ValueError(filter_dict[an_item][0][1])
        




    
    try:  dojplus=np.asarray(config_info["doJPLUS"])
    except: dojplus=False
    
    
    
    if not is_config_info_given and arg1_is_photometry_only:
        sedfilter, sed_wl, sedflux, sedfluxe, catalogue = Fit_phot.get_data("", False)
        sed_wl_new_list = []
        for cnt, afilt in enumerate(sedfilter):
            if sed_wl[cnt]=="fill":
                sed_wl_new_list.append(filter_dict[afilt][1])
        sed_wl = np.asarray(sed_wl_new_list)
        
        try:
            GaiaDR4_G_Absmag =float(_Gmag.split("pm")[0])
            GaiaDR4_G_Absmag_err =float(_Gmag.split("pm")[1])
            GaiaDR4_BP_Absmag =float(_BPmag.split("pm")[0])
            GaiaDR4_BP_Absmag_err =float(_BPmag.split("pm")[1])
            GaiaDR4_RP_Absmag =float(_RPmag.split("pm")[0])
            GaiaDR4_RP_Absmag_err =float(_RPmag.split("pm")[1])
            
            for i, j, _filt, _wl in zip([GaiaDR4_G_Absmag, GaiaDR4_BP_Absmag, GaiaDR4_RP_Absmag], [GaiaDR4_G_Absmag_err, GaiaDR4_BP_Absmag_err, GaiaDR4_RP_Absmag_err], ["GAIA/GAIA4:G", "GAIA/GAIA4:Gbp", "GAIA/GAIA4:Grp"], [5823.17, 5036.98, 7634.98]):
            
                _filt_sedflux=10**(23-(i+48.594)/2.5)  #  erg/cm2/s/Hz
                _filt_sedfluxe=np.sqrt(  ((-(0.9210340371976184*10**((i+243/5)*-0.4+23)))*j)**2   )
                
                if _filt=="GAIA/GAIA4:G": # add an extra 1% error to the G-band flux so that it is not overfitting
                    _filt_sedfluxe=np.sqrt((_filt_sedflux*0.01)**2 + _filt_sedfluxe**2)
                
                sedfilter = np.concatenate((sedfilter, np.array([_filt])))
                sed_wl = np.concatenate((sed_wl, np.array([_wl])))
                sedflux = np.concatenate((sedflux, np.array([_filt_sedflux])))
                sedfluxe = np.concatenate((sedfluxe, np.array([_filt_sedfluxe])))
                catalogue = np.concatenate((catalogue, np.array(["GaiaDR4"])))
            
            mask_out_gaia_dr3 = (sedfilter=="GAIA/GAIA3:Grp") | (sedfilter=="GAIA/GAIA3:G") | (sedfilter=="GAIA/GAIA3:Gbp")
            sedfilter=sedfilter[~mask_out_gaia_dr3]
            sed_wl=sed_wl[~mask_out_gaia_dr3]
            sedflux=sedflux[~mask_out_gaia_dr3]
            sedfluxe=sedfluxe[~mask_out_gaia_dr3]
            catalogue=catalogue[~mask_out_gaia_dr3]
            
        except: None
        
                
    
    elif dojplus and arg1_is_photometry_only:
        sedfilter, sed_wl, sedflux, sedfluxe = nploadtxt("photSED.dat",unpack=True,dtype=str,comments="#")
        
        sed_wl, sedflux, sedfluxe = sed_wl.astype(float), sedflux.astype(float), sedfluxe.astype(float)
        
        for cnt, filt in enumerate(sedfilter):
            if "SDSS_survey" in filt:  sedfilter[cnt]=filt.replace("_survey_",":")
            elif "PAN-STARRS" in filt: None
            else:  sedfilter[cnt]= "OAJ_JPLUS." + filt

            
        
        flux_conv = 3631.00
        fJy = flux_conv * 10**(sedflux/-2.5)
        fJy_e = npsqrt(np_square((-(0.9210340371976184*flux_conv*10**(sedflux*-2/5)))*sedfluxe))
        
        
        sedflux = fJy
        sedfluxe = fJy_e
        
        
        with open("photSED.dat") as jpl_fi:
            jpl_fi_lines = jpl_fi.readline()
            plax, plx_unc, reddening_Ebv = jpl_fi_lines.replace("#","").replace("\n","").split(",")
            plax, plx_unc, reddening_Ebv = float(plax), float(plx_unc), float(reddening_Ebv)
        
        
    
    else:
        sedfilter, sed_wl, sedflux, sedfluxe = np.array([]), np.array([]), np.array([]), np.array([])
        try:
            sedfilter, sed_wl, sedflux, sedfluxe, catalogue = Fit_phot.get_data("", False)
            if len(sedfilter)<=3:    sedfilter2, sed_wl2, sedflux2, sedfluxe2, catalogue2 = Fit_phot.get_data(Fit_phot.get_url_CDS(RA + " " + Dec,5), False)
            try: 
                if len(sedfilter2)>len(sedfilter):    sedfilter, sed_wl, sedflux, sedfluxe, catalogue = sedfilter2, sed_wl2, sedflux2, sedfluxe2, catalogue2
            except: None
            
            
            if len(sedfilter)>=1:
                list_gaia=[]
                if "II/328/allwise" in catalogue: allwise_found=True
                else: allwise_found=False
                for cnt, (ff, cat) in enumerate(zip(sedfilter, catalogue)):
                    if not ff in ignore_filt and not "OAJ" in ff:
                        if "SDSS" in ff:
                            if str(cat)=="J/MNRAS/508/3877/maincat": list_gaia.append(True)
                            else: list_gaia.append(False)
                        elif "PAN" in ff:
                            if cat=="II/349/ps1": list_gaia.append(True)
                            else: list_gaia.append(False)
                        elif "GAIA3" in ff:
                            if cat=="I/350/gaiaedr3" and want_gaiadr3:  list_gaia.append(True)
                            #if cat=="I/350/gaiaedr3" and ("GAIA3:Gbp" in ff or "GAIA3:Grp" in ff):  list_gaia.append(True)
                            #elif cat=="I/350/gaiaedr3" and want_gaiadr3==True:  list_gaia.append(True)
                            else: list_gaia.append(False)
                        elif "GALEX:NUV" in ff and want_galex:
                            if cat=="II/312/ais": list_gaia.append(True)
                            else: list_gaia.append(False)
                        elif want_wise1 and "WISE" in ff and "allwise" in cat and "W1" in ff: list_gaia.append(True)
                        elif want_wise1 and allwise_found==False and "WISE" in ff and str(cat)=="II/311/wise" and "W1" in ff: list_gaia.append(True)
                        elif want_wise2 and "WISE" in ff and "allwise" in cat and "W2" in ff: list_gaia.append(True)
                        elif want_wise2 and allwise_found==False and "WISE" in ff and str(cat)=="II/311/wise" and "W2" in ff: list_gaia.append(True)
                        elif want_2mass and "2MASS" in ff and not str(cat)=="J/MNRAS/472/4173/table1": list_gaia.append(True)
                        #elif "GAIA" in ff:   list_gaia.append(False)
                        #elif "XMM" in ff or "UVOT" in ff or "GALEX" in ff: list_gaia.append(False)
                        else:   list_gaia.append(False)
                    else: list_gaia.append(False)
                
                
                list_gaia=np.asarray(list_gaia)
                
                
                if len(sedfilter[list_gaia])==0:
                    for cnt, (ff, cat) in enumerate(zip(sedfilter, catalogue)):
                        if not ff in ignore_filt:
                            if "SDSS" in ff and str(cat)=="IV/38/tic":
                                list_gaia[cnt]=True
                
                sedfilter, sed_wl, sedflux, sedfluxe = sedfilter[list_gaia], sed_wl[list_gaia], sedflux[list_gaia], sedfluxe[list_gaia]
                
                
                
                
                
                masksome=sedflux>phot_min_val
                sedfilter, sed_wl, sedflux, sedfluxe = sedfilter[masksome], sed_wl[masksome], sedflux[masksome], sedfluxe[masksome]
                
                
                if want_2mass:
                    mask_nan_fluxes = ( ~((sedfilter=="2MASS:H") | (sedfilter=="2MASS:J") | (sedfilter=="2MASS:Ks"))  ) | (((sedfilter=="2MASS:H") | (sedfilter=="2MASS:J") | (sedfilter=="2MASS:Ks"))  &    (~np.isnan(sedfluxe.astype(float))))
                    sedfilter, sed_wl, sedflux, sedfluxe = sedfilter[mask_nan_fluxes], sed_wl[mask_nan_fluxes], sedflux[mask_nan_fluxes], sedfluxe[mask_nan_fluxes]
                    
                    
                    for filtername in ["2MASS:H", "2MASS:J", "2MASS:Ks"]:
                        if not filtername in ignore_filt:
                            mask1=sedfilter==filtername
                            m_wl, m_f, m_fe = npmean(sed_wl[mask1]), npmean(sedflux[mask1]), npmean(sedfluxe[mask1])
                            sedfilter, sed_wl, sedflux, sedfluxe = sedfilter[~mask1], sed_wl[~mask1], sedflux[~mask1], sedfluxe[~mask1]
                            if m_f!=0 and not np.isnan(m_fe):
                                sedfilter, sed_wl, sedflux, sedfluxe = np.append(sedfilter, filtername), np.append(sed_wl, m_wl), np.append(sedflux, m_f), np.append(sedfluxe, m_fe)
                    
                
                sedfluxe[sedfluxe==0] = npamin(sedfluxe[sedfluxe!=0])

                
                sed_wl*=10
            
            else:
                theminww_loadgrid, themaxww_loadgrid=1000,15000
                fit_phot_SED=False
                print("ALERT:")
                print("No available photometry of the source in this RA and Dec in a 5'' radius")
            
            try:
                try:
                    External_AB_mag = np.asarray(config_info["External_AB_mag"]).astype(float)
                    External_AB_mag_err = np.asarray(config_info["External_AB_mag_err"]).astype(float)
                    External_Flux_Jy=10**(23-(External_AB_mag+48.594)/2.5)  #  erg/cm2/s/Hz
                    External_Flux_Jy_err=npsqrt(  ((-(0.9210340371976184*10**((External_AB_mag+243/5)*-0.4+23)))*External_AB_mag_err)**2   )
                except:
                    External_Flux_Jy = np.asarray(config_info["External_Flux_Jy"]).astype(float)
                    External_Flux_Jy_err = np.asarray(config_info["External_Flux_Jy_err"]).astype(float)
                
                External_Filter = np.asarray(config_info["External_Filter"])
                External_wl = []
                for an_external_filt in External_Filter:
                    try:
                        External_wl.append(filter_dict[str(an_external_filt)][1])
                    except: 
                        print("External filter with name", an_external_filt, "not recognised. I am removing this filter from the list")
                        mask = External_Filter!=an_external_filt
                        External_Filter, External_wl, External_Flux_Jy, External_Flux_Jy_err = External_Filter[mask], External_wl[mask], External_Flux_Jy[mask], External_Flux_Jy_err[mask]
                        
                sedfilter, sed_wl, sedflux, sedfluxe  =  np.concatenate((sedfilter, External_Filter)), np.concatenate((sed_wl, External_wl)), np.concatenate((sedflux, External_Flux_Jy)), np.concatenate((sedfluxe, External_Flux_Jy_err))
            except: None
            
        
        except:
            try:
                External_AB_mag = np.asarray(config_info["External_AB_mag"]).astype(float)
                External_AB_mag_err = np.asarray(config_info["External_AB_mag_err"]).astype(float)
                External_Flux_Jy=10**(23-(External_AB_mag+48.594)/2.5)  #  erg/cm2/s/Hz
                External_Flux_Jy_err=npsqrt(  ((-(0.9210340371976184*10**((External_AB_mag+243/5)*-0.4+23)))*External_AB_mag_err)**2   )
            except:
                try:
                    try:
                        External_Flux_Jy = np.asarray(config_info["External_Flux_Jy"]).astype(float)
                        External_Flux_Jy_err = np.asarray(config_info["External_Flux_Jy_err"]).astype(float)
                    except:
                        External_Flux_Jy = np.asarray(config_info["extFluxJy"]).astype(float)
                        External_Flux_Jy_err = np.asarray(config_info["extFluxErrJy"]).astype(float)
                except:
                    raise ValueError("No good sources of photometry found. Consider want_gaiadr3: True, want_2mass: True, in yaml file. Alternatively, you can add your own photometry manually with External_AB_mag, External_AB_mag_err   or   External_Flux_Jy, External_Flux_Jy_err")
            try: External_Filter = np.asarray(config_info["External_Filter"])
            except: External_Filter = np.asarray(config_info["extFilters"])
            External_wl = []
            for an_external_filt in External_Filter:
                try:
                    External_wl.append(filter_dict[str(an_external_filt)][1])
                except: 
                    print("External filter with name", an_external_filt, "not recognised. I am removing this filter from the list")
                    mask = External_Filter!=an_external_filt
                    External_Filter, External_wl, External_Flux_Jy, External_Flux_Jy_err = External_Filter[mask], External_wl[mask], External_Flux_Jy[mask], External_Flux_Jy_err[mask]
                    
            sedfilter, sed_wl, sedflux, sedfluxe  =  np.concatenate((sedfilter, External_Filter)), np.concatenate((sed_wl, External_wl)), np.concatenate((sedflux, External_Flux_Jy)), np.concatenate((sedfluxe, External_Flux_Jy_err))
    
    if want_gaiadr3 and os.environ['WD_BASS_INSTALL_DIR'] == "/home/james/python_scripts_path/dwd_fit_package/":
        for cnt, ifilt in enumerate(sedfilter):
            if "gaia" in ifilt.lower():
                #raise ValueError(sedfilter[cnt], sedflux[cnt], sedfluxe[cnt], sedflux)
                if sedfluxe[cnt]<0.01*sedflux[cnt]:
                    sedfluxe[cnt]=0.01*sedflux[cnt]

        
    try: 
        if config_info["plot_phot_spectrum"]:
            plt.errorbar(sed_wl, sedflux, sedfluxe,fmt='.k');   plt.show();   plt.clf()
    except: None
        
        
    
    need_air_to_vac=False
    theminww, themaxww = 999999, -999999
    for afilt in sedfilter:
        filter_dict[afilt]
        ww, flfl  =  filter_dict[afilt][0]
        mask=flfl>=0
        ww, flfl = ww[mask], flfl[mask]
        minww, maxww = npamin(ww), npamax(ww)
        
        if minww<theminww: theminww=minww
        if maxww>themaxww: themaxww=maxww
            
        if rank==1:
            print(afilt)
        
        if "gaia" in afilt.lower() or "galex" in afilt.lower() or "wise" in afilt.lower():
            need_air_to_vac = True
        
    theminww_loadgrid = theminww-160
    themaxww_loadgrid = themaxww+160
    
    
    if theminww_loadgrid>3646:  theminww_loadgrid=3646
    if themaxww_loadgrid<6800:  themaxww_loadgrid=6800
    
    
    theminww-=60
    themaxww+=60
    if rank==1:
        print(theminww, themaxww)
    if theminww== 999999 and themaxww==-999999:  raise ValueError("The filters are likely not recognised in the script. Add them to 'filter_dict'")
    
    
    

if is_config_info_given:
    #Uniform priors over which the variables will be allowed to vary
    p0T1=config_info["p0teff"][0]  # max teff is 14000 for DA
    p0logg1=config_info["p0logg"][0]
    #if forced_Scaling=="ELM" and npamax(p0logg1)>8.3: raise ValueError("For the ELM grid, Althaus mass-temperature-radius relationships do not cover logg>8.5. Decrease the maximum logg")
    p0HoverHe1=config_info["p0HoverHe"][0]
    try:  p0scaling=np.asarray(config_info["p0scaling"]).astype(float)
    except: 
	    p0scaling = None
	    if forced_Scaling==False:
		    raise ValueError("Need to add the bounds 'p0scaling: [X,Y]' into your yaml file")



if found_parallax:
    if dojplus:
        p0parallax=[plax-6*plax_unc, plax+6*plax_unc]  # only used for plotting. gaussian prior
        if p0parallax[0]<0: p0parallax[0]=0.0001
    else:
        p0parallax=[plax-8*plax_unc, plax+8*plax_unc]  # only used for plotting. gaussian prior
        if p0parallax[0]<0: p0parallax[0]=0.0001
    

if starType1.startswith("sd") and fit_phot_SED:
    want_R=True
    Dguess = 3.086E16 * 1000/plax
    try: p0R = np.asarray(config_info["p0R"])[0].astype(float)
    except: p0R = np.array([0.1,0.3])
else:    want_R=False



pier_or_antoine="mixed"#"pier3Dphot_antoine1Dspec"
starType1_is_DA = starType1=="DA"

if starType1_is_DA and pier_or_antoine=="mixed":
    if fit_phot_SED:         wl_all_synth, flux_all_synth, Teff_all_synth, Grav_all_synth = load_models.load_models_DA_3D_NLTE(minwl=theminww_loadgrid,maxwl=themaxww_loadgrid)
    else:                    wl_all_synth, flux_all_synth, Teff_all_synth, Grav_all_synth = load_models.load_models_DA_3D_NLTE(minwl=npamin(reference_wl)-150,maxwl=npamax(reference_wl)+250);   mask_wl_5100_6200 = ((wl_all_synth<=6200) & (wl_all_synth>=5100));   wl_all_synth, flux_all_synth, Teff_all_synth, Grav_all_synth = wl_all_synth[~mask_wl_5100_6200], flux_all_synth[~mask_wl_5100_6200], Teff_all_synth[~mask_wl_5100_6200], Grav_all_synth[~mask_wl_5100_6200]
    
    if False:
        if forced_teff1==0 and forced_logg1==0:
            # Trim the grid to only include the values within p0Teff and p0logg
            
            unique_Teff_all_synth=npunique(Teff_all_synth)
            unique_Grav_all_synth=npunique(Grav_all_synth)
            
            mask_TEFF = (unique_Teff_all_synth >= p0T1[0])  &  (unique_Teff_all_synth <= p0T1[1])
            try:  mask_TEFF[npamin(npargwhere(mask_TEFF==True)) - 1] = True
            except: None
            try: mask_TEFF[npamax(npargwhere(mask_TEFF==True)) + 1] = True
            except: None
            
            min_p0logg = p0logg1[0];    max_p0logg = p0logg1[1]
            
            mask_LOGG = (unique_Grav_all_synth >= min_p0logg)  &  (unique_Grav_all_synth <= max_p0logg)
            try: mask_LOGG[npamin(npargwhere(mask_LOGG==True)) - 1] = True
            except: None
            try: mask_LOGG[npamax(npargwhere(mask_LOGG==True)) + 1] = True
            except: None
            
            
            newMinT, newMaxT = unique_Teff_all_synth[mask_TEFF][0], unique_Teff_all_synth[mask_TEFF][-1]
            newMinLogg, newMagLogg = unique_Grav_all_synth[mask_LOGG][0], unique_Grav_all_synth[mask_LOGG][-1]
            
            
            mask_atm_grid = (Teff_all_synth <= newMaxT) & (Teff_all_synth >= newMinT)  &  (Grav_all_synth <= newMagLogg) & (Grav_all_synth >= newMinLogg)
            
            wl_all_synth, flux_all_synth, Teff_all_synth, Grav_all_synth = wl_all_synth[mask_atm_grid], flux_all_synth[mask_atm_grid], Teff_all_synth[mask_atm_grid], Grav_all_synth[mask_atm_grid]
    
    
    logg_all_synth=Grav_all_synth
    unique_Teffs_synth  =  npunique(Teff_all_synth)
    
    
    
    
if starType1=="DBA" or starType1=="DB":
    # Load in the 3D DB/DBA/DC LTE spectra
    if fit_phot_SED:         wl_all, flux_all, Teff_all, Grav_all, H_over_He_all = load_models.load_models_DBA(minwl=theminww_loadgrid,maxwl=themaxww_loadgrid)
    else:                    wl_all, flux_all, Teff_all, Grav_all, H_over_He_all = load_models.load_models_DBA(minwl=npamin(reference_wl)-150,maxwl=npamax(reference_wl)+250)
    
    if forced_teff1==0 and forced_logg1==0 and forced_HoverHe1==0:
        ## Trim the grid to only include the values within p0Teff and p0logg
        
        unique_Teff_all=npunique(Teff_all)
        unique_Grav_all=npunique(Grav_all)
        
        mask_TEFF = (unique_Teff_all >= p0T1[0])  &  (unique_Teff_all <= p0T1[1])
        try: mask_TEFF[npamin(npargwhere(mask_TEFF==True)) - 1] = True
        except: None
        try:  mask_TEFF[npamax(npargwhere(mask_TEFF==True)) + 1] = True
        except: None
        
        
        mask_LOGG = (unique_Grav_all >= p0logg1[0])  &  (unique_Grav_all <= p0logg1[1])
        try: mask_LOGG[npamin(npargwhere(mask_LOGG==True)) - 1] = True
        except: None
        try: mask_LOGG[npamax(npargwhere(mask_LOGG==True)) + 1] = True
        except: None
        
        
        newMinT, newMaxT = unique_Teff_all[mask_TEFF][0], unique_Teff_all[mask_TEFF][-1]
        newMinLogg, newMaxLogg = unique_Grav_all[mask_LOGG][0], unique_Grav_all[mask_LOGG][-1]
        
        
        mask_atm_grid = (Teff_all <= newMaxT) & (Teff_all >= newMinT)  &  (Grav_all <= newMaxLogg) & (Grav_all >= newMinLogg)
        
        wl_all, flux_all, Teff_all, Grav_all, H_over_He_all = wl_all[mask_atm_grid], flux_all[mask_atm_grid], Teff_all[mask_atm_grid], Grav_all[mask_atm_grid], H_over_He_all[mask_atm_grid]
    
    logg_all=Grav_all

    #Teff_all=np.round(Teff_all,-3) # this is naughty, but decreases run time with a small loss of accuracy to normalised profiles because teff grids aren't exactly the same
    Teff_all_logg = Teff_all;   wl_all_logg = wl_all;     flux_all_logg = flux_all;      logg_all_logg = logg_all;     HoverHe_all_logg_DBA = H_over_He_all
    unique_HoverHe_DBA=npunique(HoverHe_all_logg_DBA)
    
    if starType1=="DB":
        maskDBonly=HoverHe_all_logg_DBA==30
        Teff_all_logg = Teff_all[maskDBonly];   wl_all_logg = wl_all[maskDBonly];     flux_all_logg = flux_all[maskDBonly];      logg_all_logg = logg_all[maskDBonly]
        del HoverHe_all_logg_DBA, H_over_He_all
    
    
    
if starType1=="DC":
    if fit_phot_SED:         wl_all, flux_all, Teff_all, Grav_all = load_models.load_models_DBA_1eMinus5(minwl=theminww_loadgrid,maxwl=themaxww_loadgrid)
    else:                    wl_all, flux_all, Teff_all, Grav_all = load_models.load_models_DBA_1eMinus5(minwl=npamin(reference_wl)-150,maxwl=npamax(reference_wl)+250)
    
    if False:
        if forced_teff1==0 and forced_logg1==0:
            # Trim the grid to only include the values within p0Teff and p0logg
            
            unique_Teff_all=npunique(Teff_all)
            unique_Grav_all=npunique(Grav_all)
            
            mask_TEFF = (unique_Teff_all >= p0T1[0])  &  (unique_Teff_all <= p0T1[1])
            try: mask_TEFF[npamin(npargwhere(mask_TEFF==True)) - 1] = True
            except: None
            try: mask_TEFF[npamax(npargwhere(mask_TEFF==True)) + 1] = True
            except: None
            
            
            mask_LOGG = (unique_Grav_all >= p0logg1[0])  &  (unique_Grav_all <= p0logg1[1])
            try: mask_LOGG[npamin(npargwhere(mask_LOGG==True)) - 1] = True
            except: None
            try: mask_LOGG[npamax(npargwhere(mask_LOGG==True)) + 1] = True
            except: None
            
            
            newMinT, newMaxT = unique_Teff_all[mask_TEFF][0], unique_Teff_all[mask_TEFF][-1]
            newMinLogg, newMagLogg = unique_Grav_all[mask_LOGG][0], unique_Grav_all[mask_LOGG][-1]
            
            
            mask_atm_grid = (Teff_all <= newMaxT) & (Teff_all >= newMinT)  &  (Grav_all <= newMagLogg) & (Grav_all >= newMinLogg)
            
            wl_all, flux_all, Teff_all, Grav_all = wl_all[mask_atm_grid], flux_all[mask_atm_grid], Teff_all[mask_atm_grid], Grav_all[mask_atm_grid]
    
    
    
    logg_all=np.round(Grav_all,1)
    Teff_all_logg = Teff_all;   wl_all_logg = wl_all;     flux_all_logg = flux_all;      logg_all_logg = logg_all


elif starType1=="sd":
    minP0H, maxP0H = npamin(p0HoverHe1), npamax(p0HoverHe1)
    if maxP0H>-0.041 or minP0H<-5.05:
        raise ValueError("p0HoverHe goes outside of grid bounds that are [-5.05, -0.041]")

    if fit_phot_SED:         wl_all, flux_all, Teff_all, Grav_all, H_over_He_all = load_models.load_models_Subdwarfs(minwl=theminww_loadgrid,maxwl=themaxww_loadgrid)
    else:                    wl_all, flux_all, Teff_all, Grav_all, H_over_He_all = load_models.load_models_Subdwarfs(minwl=npamin(reference_wl)-150,maxwl=npamax(reference_wl)+250)
    
    if True:
        if forced_teff1==0 and forced_logg1==0:
            # Trim the grid to only include the values within p0Teff and p0logg
            
            unique_Teff_all=npunique(Teff_all)
            unique_Grav_all=npunique(Grav_all)
            unique_H_over_He_all=npunique(H_over_He_all)
            
            mask_TEFF = (unique_Teff_all >= p0T1[0])  &  (unique_Teff_all <= p0T1[1])
            try: mask_TEFF[npamin(npargwhere(mask_TEFF==True)) - 1] = True
            except: None
            try: mask_TEFF[npamax(npargwhere(mask_TEFF==True)) + 1] = True
            except: None
            
            mask_LOGG = (unique_Grav_all >= p0logg1[0])  &  (unique_Grav_all <= p0logg1[1])
            try: mask_LOGG[npamin(npargwhere(mask_LOGG==True)) - 1] = True
            except: None
            try: mask_LOGG[npamax(npargwhere(mask_LOGG==True)) + 1] = True
            except: None
            
            min_p0HoverHe = npamin(np.array([p0HoverHe1[0], p0HoverHe1[1]]));    max_p0HoverHe = npamax(np.array([p0HoverHe1[0], p0HoverHe1[1]]))
            mask_HOVERHE = (unique_H_over_He_all >= min_p0HoverHe)  &  (unique_H_over_He_all <= max_p0HoverHe)
            try: mask_HOVERHE[npamin(npargwhere(mask_HOVERHE==True)) - 1] = True
            except: None
            try: mask_HOVERHE[npamax(npargwhere(mask_HOVERHE==True)) + 1] = True
            except: None
            
            
            newMinT, newMaxT = unique_Teff_all[mask_TEFF][0], unique_Teff_all[mask_TEFF][-1]
            newMinLogg, newMaxLogg = unique_Grav_all[mask_LOGG][0], unique_Grav_all[mask_LOGG][-1]
            newMinHoverHe, newMaxHoverHe = unique_H_over_He_all[mask_HOVERHE][0], unique_H_over_He_all[mask_HOVERHE][-1]
            
            
            mask_atm_grid = (Teff_all <= newMaxT) & (Teff_all >= newMinT)  &  (Grav_all <= newMaxLogg) & (Grav_all >= newMinLogg)  &  (H_over_He_all <= newMaxHoverHe) & (H_over_He_all >= newMinHoverHe)
            
            wl_all, flux_all, Teff_all, Grav_all, H_over_He_all = wl_all[mask_atm_grid], flux_all[mask_atm_grid], Teff_all[mask_atm_grid], Grav_all[mask_atm_grid], H_over_He_all[mask_atm_grid]
        
        

    Teff_all_logg = Teff_all;   wl_all_logg = wl_all;     flux_all_logg = flux_all;      logg_all_logg = Grav_all;     HoverHe_all_logg = H_over_He_all
    unique_Teff=npunique(Teff_all_logg)
    unique_logg=npunique(logg_all_logg)
    unique_HoverHe=npunique(HoverHe_all_logg)

elif starType1=="ELM":

    if fit_phot_SED:         wl_all, flux_all, Teff_all, Grav_all = load_models.load_models_Pier_DA_ELM(minwl=theminww_loadgrid,maxwl=themaxww_loadgrid)
    else:                    wl_all, flux_all, Teff_all, Grav_all = load_models.load_models_Pier_DA_ELM(minwl=npamin(reference_wl)-150,maxwl=npamax(reference_wl)+250)
    
    if True:
        if forced_teff1==0 and forced_logg1==0:
            # Trim the grid to only include the values within p0Teff and p0logg
            
            unique_Teff_all=npunique(Teff_all)
            unique_Grav_all=npunique(Grav_all)
            
            mask_TEFF = (unique_Teff_all >= p0T1[0])  &  (unique_Teff_all <= p0T1[1])
            try: mask_TEFF[npamin(npargwhere(mask_TEFF==True)) - 1] = True
            except: None
            try: mask_TEFF[npamax(npargwhere(mask_TEFF==True)) + 1] = True
            except: None
            
            mask_LOGG = (unique_Grav_all >= p0logg1[0])  &  (unique_Grav_all <= p0logg1[1])
            try: mask_LOGG[npamin(npargwhere(mask_LOGG==True)) - 1] = True
            except: None
            try: mask_LOGG[npamax(npargwhere(mask_LOGG==True)) + 1] = True
            except: None
            
            
            newMinT, newMaxT = unique_Teff_all[mask_TEFF][0], unique_Teff_all[mask_TEFF][-1]
            newMinLogg, newMaxLogg = unique_Grav_all[mask_LOGG][0], unique_Grav_all[mask_LOGG][-1]
            
            
            mask_atm_grid = (Teff_all <= newMaxT) & (Teff_all >= newMinT)  &  (Grav_all <= newMaxLogg) & (Grav_all >= newMinLogg)
            
            wl_all, flux_all, Teff_all, Grav_all = wl_all[mask_atm_grid], flux_all[mask_atm_grid], Teff_all[mask_atm_grid], Grav_all[mask_atm_grid]
        
        

    Teff_all_logg = Teff_all;   wl_all_logg = wl_all;     flux_all_logg = flux_all;      logg_all_logg = Grav_all
    unique_Teff=npunique(Teff_all_logg)
    unique_logg=npunique(logg_all_logg)

    
    
    
try:    stack_spectra=np.asarray(config_info["stack_spectra"]).astype(bool)
except: stack_spectra=False

if not arg1_is_photometry_only:
    @njit
    def linear_fit_weighted(x, y, yerr):
        """
        Weighted linear regression (handles y errors).
        Returns slope (m), intercept (b).
        
        Parameters
        ----------
        x : 1D array
            Independent variable
        y : 1D array
            Dependent variable
        yerr : 1D array
            Errors on y (must be > 0)
        """
        w = 1.0 / (yerr * yerr)  # weights

        sw = np.sum(w)
        swx = np.sum(w * x)
        swy = np.sum(w * y)
        swxx = np.sum(w * x * x)
        swxy = np.sum(w * x * y)

        denom = sw * swxx - swx * swx
        if denom == 0:
            return 0.0, 0.0

        m = (sw * swxy - swx * swy) / denom
        b = (swy - m * swx) / sw
        return m, b


    @njit
    def linear_fit(x, y):
        """
        Simple linear regression (unweighted) using np.sum.
        Returns slope (m) and intercept (b).

        Parameters
        ----------
        x : 1D array
            Independent variable
        y : 1D array
            Dependent variable
        """
        n = x.size

        sum_x = np.sum(x)
        sum_y = np.sum(y)
        sum_xx = np.sum(x * x)
        sum_xy = np.sum(x * y)

        denom = n * sum_xx - sum_x * sum_x

        m = (n * sum_xy - sum_x * sum_y) / denom
        b = (sum_y - m * sum_x) / n
        return m, b



    # Normalise the input data
    @njit
    def gauss_if_no_flux_error(x, a, mu, sigma, b):
        return (a * np.exp(-np_square(x-mu) / sigma) + b )#   /  (x*mmm+ccc)
        #return ((a/sigma/npsqrt(2*np_pi)) * np.exp(-0.5 * np_square((x-mu)/sigma)) + b)  /  (x*mmm+ccc)


    from scipy.optimize import curve_fit
    list_norm_wl_grids, list_normalised_flux, list_normalised_err = [], [], []
    mask_out_Ha_min_all, mask_out_Ha_max_all, cut_limits_min_all, cut_limits_max_all = [], [], [], []

    min_wl_all_files, max_wl_all_files = 9E9, 0
    spec_wl, spec_fl, spec_fle = [], [], []
    if os.environ['WD_BASS_INSTALL_DIR'] == "/home/james/python_scripts_path/dwd_fit_package/": JM_environment=True
    else: JM_environment=False
    # Normalise the input data
    getcwd = os.getcwd()
    spectra_source_type_is_wl_flux_fluxerr = spectra_source_type=="wl_flux_fluxerr"
    planet_search=False
    for files, normaliseHa, cut_Ha, ref_wl in zip(input_files, normaliseHa_all, cut_Ha_all, reference_wl):
        if spectra_source_type_is_wl_flux_fluxerr:
            try:  
                if JM_environment:
                    if "BD-07_" in files or files.startswith("SALT_CD-38") or files.startswith("SALT_CPD-69") or "HD340611_" in files or "LAN51_" in files or "VDN_DRA_" in files or "WOLF28_" in files:
                        planet_search = True
                        raise ValueError
                    
                    
                if JM_environment and ((files.startswith("DESI_") or (files.startswith("SDSS")) and not "COADD" in files)):
                    #wl_data, flux_data, ivar_data = nploadtxt(getcwd+"/"+files, skiprows=1, usecols=(0,1,2),unpack=True)  #  if you have flux errors, files are loaded in normally. Great.
                    wl_data, flux_data, ivar_data, bitmask = nploadtxt(getcwd+"/"+files, skiprows=1,unpack=True)  #  if you have flux errors, files are loaded in normally. Great.
                    
                    line1 = open(getcwd+"/"+files).readline()
                    if "vacuum=True" in line1 or "vacuum_wl_red=True" in line1:
                        s = 10**4/wl_data
                        n = 1 + 0.0000834254 + 0.02406147 / (130 - s**2) + 0.00015998 / (38.9 - s**2)
                        wl_data /= n
                        del s, n
                        
                    # DESI SPECTRA ARE HELIOCENTRIC VELOCITY CORRECTED  
                    # """4.4.3. Solar system barycentric velocity correction:    The wavelength are corrected for the shift due the relative velocity of the Earth with respect to the solar system barycenter. We apply the same correction to all fibers of an exposure, using the velocity shift calculated for the center of the field of view. Our approach is to apply the opposite correction to the wavelength array used for the spectral extraction (see §4.5), and then simply correct the reported wavelength. This avoids any resampling of the extracted spectra and in consequence does not introduce any extra correlation between the flux values
                    # SDSS ARE NOT HELIOCENTRIC CORRECTED. So, I apply this below:
                        
                    if files.startswith("SDSS"):
                        split = line1.split(", ")
                        for i in split:
                            if i.startswith("helio_red"):
                                helio_corr_vel = float(i.replace("helio_red=",""))
                                break
                        wl_data +=  wl_data * helio_corr_vel/speed_of_light
                    
                    mask_JM = bitmask==0 # get rid of all bad bitmask points
                    wl_data, flux_data, ivar_data = wl_data[mask_JM], flux_data[mask_JM], ivar_data[mask_JM]
                    snr = flux_data * np.sqrt(ivar_data)
                
                    
                    flux_data*=1E-17
                    flux_data = 3.33564095E+04 * flux_data * np_square(wl_data) / 1E23   # convert to  erg/cm^2/s/Hz
                    flux_e_data = flux_data/snr
                    
                else:
                    wl_data, flux_data, flux_e_data = nploadtxt(getcwd+"/"+files, skiprows=1,unpack=True)  #  if you have flux errors, files are loaded in normally. Great.
            except:
                try:
                    if "LAMOST_COADD" in files or "DESI_" in files:
                        wl_data, flux_data = nploadtxt(getcwd+"/"+files, skiprows=1, unpack=True,usecols=[0,1])
                        #cut_limits_min, cut_limits_max = ref_wl+cut_Ha[0],  ref_wl+cut_Ha[1]
                        #norm_limits_min, norm_limits_max = ref_wl+normaliseHa[0],  ref_wl+normaliseHa[1]
                        #mask_cut = (wl_data>=cut_limits_min) & (wl_data<=cut_limits_max)
                        #mask_norm = ((wl_data>=cut_limits_min) & (wl_data<=norm_limits_min)) | ((wl_data<=cut_limits_max) & (wl_data>=norm_limits_max))
                    
                        #med_flux = np.median(flux_data[mask_norm])   # this gets the median flux of the normalised region
                        flux_e_data = flux_data /25
                    else:
                        if planet_search: raise ValueError
                        elif os.environ['WD_BASS_INSTALL_DIR'] == JM_environment and files.startswith("SDSS"):
                            wl_data, flux_data, ivar, bitmask = nploadtxt(getcwd+"/"+files, skiprows=1, unpack=True)
                            wl_data, flux_data, ivar = wl_data[bitmask==0], flux_data[bitmask==0], ivar[bitmask==0]
                            snr = flux_data * np.sqrt(ivar)
                            flux_e_data = flux_data/snr
                        else:
                            wl_data, flux_data, flux_e_data = nploadtxt(getcwd+"/"+files, skiprows=1, unpack=True,usecols=[0,1,2])
                except:
                    ##### this part of the code is for when you do not have flux errors. I do my best to guess the SNR of the data given an expected continuum SNR under the assumption that your spectral line follows a gaussian profile. In the "gauss" function below, mmm and ccc are included to fit the general trend of the continuum as a linear fit. 
                    if not JM_environment: raise ValueError("Should include flux errors. I do put a workaround at this part of the code, but use it carefully and make sure to assign the right value to predicted_SNR_of_normalise_region_per_pixel. This largely controls the RV errors")
                
                    ##### I used this method to fit to FIES observations as errors are not output in its reduction pipeline
                    try: wl_data, flux_data = nploadtxt(getcwd+"/"+files, skiprows=2, unpack=True)
                    except: 
                        if planet_search:  wl_data, flux_data = nploadtxt(getcwd+"/"+files, skiprows=2, usecols=[0,1], unpack=True)
                        else: raise ValueError
                    
                    if (files.startswith("SALT_CD-38") or files.startswith("SALT_CPD-69")) and not "tell_corr" in files:
                        mask_skylines = ((wl_data>6557.6) & (wl_data<6557.96))  |  ((wl_data>6557.948) & (wl_data<6558.176))  |  ((wl_data>6564.57) & (wl_data<6565.06))  |  ((wl_data>6560.85) & (wl_data<6561.3))  |  ((wl_data>6561.6) & (wl_data<6561.87))  |  ((wl_data>6558.58) & (wl_data<6558.93))  |  ((wl_data>6556.87) & (wl_data<6557.32))
                        wl_data, flux_data = wl_data[~mask_skylines], flux_data[~mask_skylines]
                
                    cut_limits_min, cut_limits_max = ref_wl+cut_Ha[0],  ref_wl+cut_Ha[1]
                    norm_limits_min, norm_limits_max = ref_wl+normaliseHa[0],  ref_wl+normaliseHa[1]
                
                
                    mask_cut = (wl_data>=cut_limits_min) & (wl_data<=cut_limits_max)
                    mask_norm = ((wl_data>=cut_limits_min) & (wl_data<=norm_limits_min)) | ((wl_data<=cut_limits_max) & (wl_data>=norm_limits_max))
                
                
                    popt, pcov = curve_fit(gauss_if_no_flux_error, wl_data[mask_cut], flux_data[mask_cut], p0 = [-0.8, ref_wl, 10, 1], bounds=[[minus_npinf,ref_wl-5,0,0], [0,ref_wl+5,80,np_inf]])
                
                    # plt.plot(wl_data[mask_cut], flux_data[mask_cut], c='k');  plt.plot(wl_data[mask_cut], gauss_if_no_flux_error(wl_data[mask_cut], *popt));  plt.show();  plt.close()
                
                    med_flux = np.median(flux_data[mask_norm])   # this gets the median flux of the normalised region
                
                
                    # 40min exptime FIES, B, 1.2 airmass, Gaia G mag, R. For Wolf 28, Ca II
                    if "BD-07_" in files:  predicted_SNR_of_normalise_region_per_pixel = 25.89
                    elif "HD340611_" in files:  predicted_SNR_of_normalise_region_per_pixel = 38.47
                    elif "LAN51_" in files:  predicted_SNR_of_normalise_region_per_pixel = 25.51
                    elif "VDN_DRA_" in files:  predicted_SNR_of_normalise_region_per_pixel = 26.93
                    elif "WOLF28_" in files:  predicted_SNR_of_normalise_region_per_pixel = 12.25
                    else: predicted_SNR_of_normalise_region_per_pixel = 25  # this is the predicted flux of the normalised part of the spectrum.  I use this to predict what the SNR is for all other pixels below
                    
                    
                    # DO THIS WHEN HOME. QUOTE CONTINUUM SNR
                    if files.startswith("SALT_CD-38"):
                        if "60718.1" in files:# date=="20250211":
                            snr_cont_red = 80;  snr_cont_blue = 110
                        elif "60739.0" in files:#date=="20250304":
                            snr_cont_red = 70;  snr_cont_blue = 90
                        elif "60745.0" in files:#date=="20250310":
                            snr_cont_red = 60;  snr_cont_blue = 80
                        elif "60749.0" in files:#date=="20250314":
                            snr_cont_red = 70;  snr_cont_blue = 85
                        else: raise ValueError
                    elif files.startswith("SALT_CPD-69"):
                        if "60626.84" in files: #date=="202411120014":
                            snr_cont_red = 50;  snr_cont_blue = 60
                        elif "60626.87" in files: #date=="202411120015":
                            snr_cont_red = 75;  snr_cont_blue = 90
                        elif "60643.8" in files: #date=="20241129":
                            snr_cont_red = 70;  snr_cont_blue = 80
                        elif "60651.7" in files: #date=="20241207":
                            snr_cont_red = 75;  snr_cont_blue = 95
                        elif "60660.8" in files: #date=="20241216":
                            snr_cont_red = 80;  snr_cont_blue = 100
                        elif "60682.8" in files: #date=="20250107":
                            snr_cont_red = 70;  snr_cont_blue = 80
                        elif "60685.8" in files: #date=="20250110":
                            snr_cont_red = 50;  snr_cont_blue = 60
                        elif "60690.8" in files: #date=="20250115":
                            snr_cont_red = 65;  snr_cont_blue = 80
                        elif "60703.8" in files: #date=="20250128":
                            snr_cont_red = 50;  snr_cont_blue = 60
                        elif "60711.7" in files: #date=="20250205":
                            snr_cont_red = 50;  snr_cont_blue = 55
                        else: raise ValueError
                    elif files.startswith("SALT_Wolf28"):
                        if "60630.8" in files: #date=="20241116":
                            snr_cont_red = 60;  snr_cont_blue = 20 # this is around Ca doublet
                        else: raise ValueError
                    
                    
                    if files.startswith("SALT_CD-38") or files.startswith("SALT_CPD-69") or files.startswith("SALT_Wolf28"):
                        if "red" in files:      predicted_SNR_of_normalise_region_per_pixel = snr_cont_red
                        elif "blue" in files:   predicted_SNR_of_normalise_region_per_pixel = snr_cont_blue
                        else: raise ValueError
                
                    flux_e_data = med_flux /predicted_SNR_of_normalise_region_per_pixel   *  npsqrt(med_flux/gauss_if_no_flux_error(wl_data, *popt))  # propogate SNR to all parts of the spectrum. I assume that there is no detector readout noise and so your SNR only depends on the root(#photons)
                
                    #plt.plot(wl_data[mask_cut], flux_e_data[mask_cut]);   plt.plot(wl_data[mask_cut], flux_data[mask_cut],c='k');   plt.show();  plt.close()
                
                    flux_e_data[flux_e_data<=0] = npamax(flux_e_data[mask_cut][flux_e_data[mask_cut]>0]) #  if negative flux, the error on these measurements is taken as the maximum positive error. Bit arbitrary... better to have actual flux errors!! I do this in case there is a big negative outlier (e.g. poor sky subtraction)
                
            
        elif spectra_source_type=="Xshooter":
            from astropy.io import fits
            hdul=fits.open(files)
            header=hdul[0].header;  #plt.title(header["SPEC_RES"])
            arm=header["HIERARCH ESO SEQ ARM"]
            data=hdul[1].data
            
            
            qual, snr = data["qual"][0],  data["snr"][0]
            mask=((qual==0) & (snr>2))
            
            wl_data=data["wave"][0][mask]*10
            flux_data=data["flux"][0][mask]   # erg cm-2 s-1 AA-1
            flux_e_data=data["err"][0][mask]  # erg cm-2 s-1 AA-1
            
            flux_data = 3.33564095E+04 * flux_data * np_square(wl_data) / 1E23   # convert to  erg/cm^2/s/Hz
            flux_e_data = 3.33564095E+04 * flux_e_data * np_square(wl_data) / 1E23 # convert to erg/cm^2/s/Hz
        
        


        args = np.argsort(wl_data)
        wl_data,  flux_data, flux_e_data = wl_data[args],   flux_data[args],  flux_e_data[args]
        # I deredden the observed spectra (spectra, not flux calibrated photometry - this is modelled with a reddened synthetic spectrum) so that the synthetic spectra do not need to be redenned every iteration. This may become an issue if you have very low resolution (R<100) data, but otherwise it's not something to worry about
        
        
        extinguish_factor = ext.extinguish(wl_data*u.AA, Ebv=reddening_Ebv)
        flux_data /= extinguish_factor
        flux_e_data /= extinguish_factor
        
        
        minwlhere=wl_data[0];        maxwlhere=wl_data[-1]  #  wl_data is sorted, so first and last is npamin and npamax
        
        if not (ref_wl < maxwlhere and ref_wl > minwlhere) and minwlhere<ref_wl-100: raise ValueError("File named: " + str(files) + "  does not have a valid reference wl (" + str(ref_wl) + ", while the minimum wl in the file was "+str(minwlhere)+")")
        if minwlhere<min_wl_all_files:     min_wl_all_files = minwlhere -50
        if maxwlhere>max_wl_all_files:     max_wl_all_files = maxwlhere +50
	
	
        if stack_spectra==False:
        	cut_limits_min, cut_limits_max = ref_wl+cut_Ha[0],  ref_wl+cut_Ha[1]
        	cut_limits_min_all.append(cut_limits_min);    cut_limits_max_all.append(cut_limits_max)
        	
        	
        	mask_out_Ha_min, mask_out_Ha_max = ref_wl+normaliseHa[0],  ref_wl+normaliseHa[1]
        	mask_out_Ha_min_all.append(mask_out_Ha_min);    mask_out_Ha_max_all.append(mask_out_Ha_max)
        	
        	if high_RV_amp:   mask_out = (wl_data>cut_limits_min-20) & (wl_data<cut_limits_max+20) #  if I want to allow high RV amps where the cuts are dynamic, extend the range that is snipped to allow for it. DO NOT INCLUDE THIS AS A NEW LIMIT THOUGH! (line above) I am not changing the yaml file limits globally. 20A is arbitrary
        	else:             mask_out = (wl_data>cut_limits_min) & (wl_data<cut_limits_max)
        	wl_data=wl_data[mask_out];   flux_data = flux_data[mask_out];   flux_e_data = flux_e_data[mask_out]
        	
        	mask_norm = ((wl_data<mask_out_Ha_min) | (wl_data>mask_out_Ha_max))  #  & (wl_data>cut_limits_min) & (wl_data<cut_limits_max)
        	
        	wl_data_normmask = wl_data[mask_norm]; flux_data_normmask = flux_data[mask_norm];   fluxe_data_normmask = flux_e_data[mask_norm]
        
        
        	good=flux_data_normmask==flux_data_normmask
        	while True:
        	    current_length = len(flux_data_normmask[good])
        	    #m,c = polyfit(wl_data_normmask[good], flux_data_normmask[good], w=1/fluxe_data_normmask[good], deg=1)
        	    m,c = linear_fit_weighted(wl_data_normmask[good], flux_data_normmask[good], fluxe_data_normmask[good])
        	    
        	    
        	    flux_norm_sigma_clip = flux_data_normmask - (m*wl_data_normmask+c)
        	    
        	    std = np.std(flux_data_normmask[good])
        	    good = good & ((np.abs(flux_norm_sigma_clip)  < 1.5*abs(std)))
        	    
        	    #plt.scatter(wl_data_normmask[~good], flux_data_normmask[~good],c='r')
        	    
        	    if len(flux_data_normmask[good]) == current_length:
        	    	break
        	
        	#plt.plot(wl_data[mask_norm], flux_data[mask_norm]);   plt.show();   plt.clf()
        	list_norm_wl_grids.append(wl_data);     list_normalised_flux.append(flux_data/(m*wl_data+c));     list_normalised_err.append(flux_e_data/(m*wl_data+c))
        else:
        	spec_wl.append(wl_data);  spec_fl.append(flux_data);  spec_fle.append(flux_e_data)  #  store the values pre normalisation, allow for stacking

else:
    list_norm_wl_grids, list_normalised_flux, list_normalised_err = [], [], []



if stack_spectra:
	from scipy.optimize import curve_fit
	## here I am going to stack spectra in X phase bins if desired. It will be useful for WDJ022558 and maybe others
	#want_stacking_bins, want_stacking_period_T0, want_stacking_period, want_stacking_pdot = np.asarray(config_info["want_galex"])  # period in seconds, pdot in s\,s-1
	
	stack_spectra_bins=np.asarray(config_info["stack_spectra_bins"]).astype(int)
	try:  stack_spectra_T0=np.asarray(config_info["stack_spectra_T0"]).astype(float)
	except: print("No stack_spectra_T0 included in the input file. I am assuming 0");  stack_spectra_T0=0
	try: stack_spectra_P0=np.asarray(config_info["stack_spectra_P0"]).astype(float)
	except: raise ValueError("If stacking, you need to say a period to fold on - stack_spectra_P0. The HJD_values time unit needs to be days. You may also supply a pdot - stack_spectra_Pdot. If you're doing this, I assume that seconds per second (s s-1) are the units of Pdot even though P0 is in days.")
	try:     stack_spectra_Pdot=np.asarray(config_info["stack_spectra_Pdot"]).astype(float);  stack_spectra_P0seconds=stack_spectra_P0*86400
	except:  stack_spectra_Pdot=0
	

	arr = nplinspace(0,1,stack_spectra_bins+1);    diff=np.diff(arr);    midpoints=diff/2
	new_share_rv, list_cut, list_norm, list_mod, list_res, list_refwl, list_input_files, list_HJD_values, list_sig, list_RVbounds = [], [], [], [], [], [], [], [], [], []
	for cn, val in enumerate(share_rv):
		if val==-1: new_share_rv.append(cn)
		else: new_share_rv.append(val)
	new_share_rv = np.asarray(new_share_rv)


	if stack_spectra_Pdot!=0:
		E=(HJD_values-stack_spectra_T0)/stack_spectra_P0
		OminusC = 0.5*stack_spectra_P0seconds*stack_spectra_Pdot*np_square(E)
		HJD_values-=OminusC/86400
	
	
	for midpoint in np.round(arr[:-1]+midpoints,15):  #  i round it to 15dp here because without it the floating point precision goes funny
		process_shareRV_val=[]
		for s, hjd in zip(new_share_rv, HJD_values-stack_spectra_T0):
			if (hjd%stack_spectra_P0)/stack_spectra_P0 >= midpoint-midpoints[0] and hjd%(stack_spectra_P0)/stack_spectra_P0 < midpoint+midpoints[0]:
				process_shareRV_val.append(s)
		
		bin_shareRV_val=npunique(process_shareRV_val)
		
		bin_wls, bin_flux, bin_fluxe = [], [], []
		if len(bin_shareRV_val)>1:
			mask=new_share_rv!=new_share_rv
			for vv in bin_shareRV_val:
				mask = mask | (new_share_rv==vv)
			
			for index in npargwhere(mask==True):
				index=index[0]
				bin_wls.append(spec_wl[index]);  bin_flux.append(spec_fl[index]);  bin_fluxe.append(spec_fle[index])
			
			
			process_modelHa, process_normaliseHa_all, process_cut_Ha_all, process_resolutions, process_reference_wl, process_RV_boundaries1, process_sigma_clip = modelHa[mask], normaliseHa_all[mask], cut_Ha_all[mask], resolutions[mask], reference_wl[mask], RV_boundaries1[mask], sigma_clip[mask]
			
			for un_refwl in npunique(process_reference_wl):
				un_resolution = npunique(process_resolutions[process_reference_wl==un_refwl])
				if len(un_resolution) > 1: raise ValueError("Trying to stack spectra that have different spectral resolutions for equal refwl")
				else: un_resolution = un_resolution[0]
				all_flux, all_fluxe = [], []
				min_cut, max_cut, min_norm, max_norm, min_model, max_model, min_asig, min_RVbound, max_RVbound = 9999, -9999, -9999, 9999, -9999, 9999, 9999, -9999, 9999
				first_time=True
				for cn, (a_refwl, a_mod, a_norm, a_cut, a_sig, a_RVbound) in enumerate(zip(process_reference_wl, process_modelHa, process_normaliseHa_all, process_cut_Ha_all, process_sigma_clip, process_RV_boundaries1)):
					if un_refwl==a_refwl:
						wl, fl, fle = bin_wls[cn], bin_flux[cn], bin_fluxe[cn]
						
						mask_wave = ((wl-un_refwl)>a_cut[0]) & ((wl-un_refwl)<a_cut[1])
						
						wl, fl, fle = wl[mask_wave], fl[mask_wave], fle[mask_wave]
						
						if len(all_flux)==0: wl_axis = wl
						else:                     fl = interp(wl_axis, wl, fl,left=9999,right=9999);  fle = interp(wl_axis, wl, fle,left=9999,right=9999)
						
						
						def apply_vertical_shift(x,a):
							return stored_flux[mask]/a
						
						if first_time:   # store first spectrum, use it to scale all other spectra
							stored_flux, stored_fluxe = fl, fle;     first_time=False
						else:
							mask = (stored_flux != 9999) & (fl != 9999)
							popt, _ = curve_fit(apply_vertical_shift, wl_axis[mask], fl[mask],sigma=npsqrt(np_square(fle[mask]) + np_square(stored_fluxe[mask])))
							fl*=popt;  fle*=popt


						all_flux.append(fl);  all_fluxe.append(fle)
						
						if a_norm[0] > min_norm:  min_norm = a_norm[0]
						if a_norm[1] < max_norm:  max_norm = a_norm[1]
						if a_cut[0]  < min_cut:   min_cut  = a_cut[0]
						if a_cut[1]  > max_cut:   max_cut  = a_cut[1]
						if a_mod[0]  > min_model: min_model= a_mod[0]
						if a_mod[1]  < max_model: max_model= a_mod[1]
						if a_sig < min_asig:            min_asig = a_sig
						if a_RVbound[0] > min_RVbound:  min_RVbound = a_RVbound[0]
						if a_RVbound[1] < max_RVbound:  max_RVbound = a_RVbound[1]
						
						
						
				all_flux, all_fluxe = np.asarray(all_flux), np.asarray(all_fluxe)
				
				stacked_spec_flux, stacked_spec_err = [], []
				for a,b in zip(all_flux.T, all_fluxe.T):
					mask=(a!=9999) & (b!=9999) & (b>0)
					a, b = a[mask], b[mask]
					if len(a)>1:  stacked_spec_flux.append(np.average(a, weights=b));     stacked_spec_err.append(npsqrt(np.cov(a, aweights=b)))
					else:         stacked_spec_flux.append(a[0]);     stacked_spec_err.append(b[0])
				
				
				stacked_spec_flux, stacked_spec_err = np.asarray(stacked_spec_flux), np.asarray(stacked_spec_err)
				
				
				resid=np.abs(stacked_spec_flux-np.median(stacked_spec_flux))
				mask_again = resid/np.std(resid) < 10 # not sure why, but sometimes the np.average(a, weights=b) comes out to be a stupidly high number. I'll clip it out in case of a spurious point
				wl_axis, stacked_spec_flux, stacked_spec_err = wl_axis[mask_again], stacked_spec_flux[mask_again], stacked_spec_err[mask_again]
				
				
				mask_norm = (wl_axis>un_refwl+min_cut) & (wl_axis<un_refwl+max_cut) & ((wl_axis<un_refwl+min_norm) | (wl_axis>un_refwl+max_norm))
				wl_data_normmask = wl_axis[mask_norm]; flux_data_normmask = stacked_spec_flux[mask_norm];   fluxe_data_normmask = stacked_spec_err[mask_norm]
				
				
				group_left_of_centre = wl_data_normmask<un_refwl;                           group_right_of_centre = wl_data_normmask>un_refwl
				std_left, std_right = np.std(flux_data_normmask[group_left_of_centre]),     np.std(flux_data_normmask[group_right_of_centre])
				med_left, med_right = np.median(flux_data_normmask[group_left_of_centre]),  np.median(flux_data_normmask[group_right_of_centre])
				
				
				
				mask = ((flux_data_normmask > med_left-2.5*std_left) & (flux_data_normmask < med_left+2.5*std_left)) | ((flux_data_normmask > med_right-2.5*std_right) & (flux_data_normmask < med_right+2.5*std_right))
				wl_data_normmask = wl_data_normmask[mask]; flux_data_normmask = flux_data_normmask[mask];   fluxe_data_normmask = fluxe_data_normmask[mask]
				
			
				good=flux_data_normmask==flux_data_normmask
				while True:
				    current_length = len(flux_data_normmask[good])
				    #m,c = polyfit(wl_data_normmask[good], flux_data_normmask[good], w=1/fluxe_data_normmask[good], deg=1)
				    m,c = linear_fit_weighted(wl_data_normmask[good], flux_data_normmask[good], fluxe_data_normmask[good])
				    
				    flux_norm_sigma_clip = flux_data_normmask - (m*wl_data_normmask+c)
				    
				    std = np.std(flux_data_normmask[good])
				    good = good & ((np.abs(flux_norm_sigma_clip)  < 2*abs(std)))
				    
				    if len(flux_data_normmask[good]) == current_length:    break
				
				normalised_wl_grid = wl_axis;    normalised_flux = stacked_spec_flux/(m*wl_axis+c);    normalised_err = stacked_spec_err/(m*wl_axis+c)
				
				
				mask = normalised_flux< 10*np.median(normalised_flux)
				normalised_wl_grid, normalised_flux, normalised_err = normalised_wl_grid[mask], normalised_flux[mask], normalised_err[mask]
				
					
				list_norm_wl_grids.append(normalised_wl_grid);     list_normalised_flux.append(normalised_flux);     list_normalised_err.append(normalised_err);   list_HJD_values.append(midpoint)
				list_cut.append([min_cut, max_cut]);  list_norm.append([min_norm, max_norm]);   list_mod.append([min_model, max_model]);  list_res.append(un_resolution);   list_refwl.append(un_refwl);  list_input_files.append("Stack"+str(midpoint).replace(".","p"));   list_sig.append(min_asig);   list_RVbounds.append([min_RVbound, max_RVbound])
				


	list_HJD_values, list_cut, list_norm, list_mod, list_res, list_refwl, list_input_files, list_sig, list_RVbounds = np.asarray(list_HJD_values), np.asarray(list_cut), np.asarray(list_norm), np.asarray(list_mod), np.asarray(list_res), np.asarray(list_refwl), np.asarray(list_input_files), np.asarray(list_sig), np.asarray(list_RVbounds)


	# get a list of indices for sorting, then sort indices first by refwl then by the bin number
	indices = list(range(len(list_refwl)))
	args = sorted(indices, key=lambda i: (-list_refwl[i], list_HJD_values[i]))

	list_norm_wl_grids = [list_norm_wl_grids[i] for i in args];    list_normalised_flux = [list_normalised_flux[i] for i in args];    list_normalised_err = [list_normalised_err[i] for i in args]

	list_HJD_values, list_cut, list_norm, list_mod, list_res, list_refwl, list_input_files, list_sig, list_RVbounds = list_HJD_values[args], list_cut[args], list_norm[args], list_mod[args], list_res[args], list_refwl[args], list_input_files[args], list_sig[args], list_RVbounds[args]


	max_wl=npamax(list_refwl)
	done_midpoint, final_shareRV = [], []
	for aHjd, aRefwl in zip(list_HJD_values, list_refwl):
		if aRefwl==max_wl:    final_shareRV.append(-1);   done_midpoint.append(aHjd)
		else:                 final_shareRV.append(npargwhere(aHjd==done_midpoint)[0][0])

	final_shareRV=np.asarray(final_shareRV)


	#for c, d,e,f,g,h,i,j,k,l in zip(list_HJD_values, list_mod, list_norm, list_cut, list_res, list_refwl, list_input_files, list_sig, list_RVbounds, final_shareRV): # list_norm_wl_grids, list_normalised_flux, list_normalised_err
	#	print(c,d,e,f,g,h,i,j,k,l)


	modelHa,  normaliseHa_all,  cut_Ha_all = list_mod,  list_norm,  list_cut
	resolutions=list_res;    reference_wl=list_refwl;    share_rv=final_shareRV;    RV_boundaries1=list_RVbounds;    HJD_values=list_HJD_values;    input_files=list_input_files;     sigma_clip=list_sig


	for rr, cc, nn in zip(reference_wl, cut_Ha_all, normaliseHa_all):
		cut_limits_min, cut_limits_max = rr+cc[0],  rr+cc[1]
		cut_limits_min_all.append(cut_limits_min);    cut_limits_max_all.append(cut_limits_max)

		mask_out_Ha_min, mask_out_Ha_max = rr+nn[0],  rr+nn[1]
		mask_out_Ha_min_all.append(mask_out_Ha_min);    mask_out_Ha_max_all.append(mask_out_Ha_max)





ndim, num_DBA = 0, 0
p0range = np.array([]);   p0labels = np.array([])
pos_min = np.array([]);   pos_max = np.array([])
used_RV_boundaries, star_DBA = [], []



if starType1.startswith("D") or starType1.startswith("sd") or starType1=="ELM":
    if sys_arg1 == "ATM" or arg1_is_photometry_only:

        for cn, (fteff, flogg, fHHe, starType) in enumerate(zip([forced_teff1], [forced_logg1], [forced_HoverHe1], [starType1])):
            if fteff == 0 and flogg == 0:
                ndim+=2 # teff + logg
                p0range = np.array([p0T1, p0logg1]);         p0labels = np.array(["T1", "logg1"])
                pos_min = np.array([p0T1[0], p0logg1[0]]);   pos_max = np.array([p0T1[1], p0logg1[1]])
            elif fteff == 0:
                ndim+=1 # teff
                p0range = np.array([p0T1]);         p0labels = np.array(["T1"])
                pos_min = np.array([p0T1[0]]);   pos_max = np.array([p0T1[1]])
            elif flogg == 0:
                ndim+=1 # logg
                p0range = np.array([p0logg1]);         p0labels = np.array(["logg"])
                pos_min = np.array([p0logg1[0]]);   pos_max = np.array([p0logg1[1]])
            
            if starType=="DBA" or starType.startswith("sd") and fHHe==0:
                num_DBA+=1
                star_DBA.append(str(cn+1))

        for xx in range(num_DBA):
            ndim+=1 # teff + logg + H/He
            if star_DBA[xx]=="1":
                p0range = np.concatenate((p0range, np.array([p0HoverHe1])));         p0labels = np.concatenate((p0labels, np.array(["H/He1"])))
                pos_min = np.concatenate((pos_min, np.array([p0HoverHe1[0]])));   pos_max = np.concatenate((pos_max, np.array([p0HoverHe1[1]])))

    if not arg1_is_photometry_only:
        if not (isinstance(forced_P0, float) and isinstance(forced_T0, float)):
            if forced_K1==False:
                for i, (fi, arv, arvBounds1) in enumerate(zip(input_files, share_rv, RV_boundaries1)):
                    if arv==-1:
                        # this is to configure the unique RVs in the mcmc
                        pos_min = np.append(pos_min, arvBounds1[0]);   pos_max = np.append(pos_max, arvBounds1[1])
                        ndim+=1 #Number of individual RVs to vary in the mcmc run
                        
                        # this is for corner plotting
                        try:      p0range = np.concatenate((p0range, np.array([arvBounds1])))
                        except:   p0range = np.array([arvBounds1])
                        p0labels = np.append(p0labels,"RV1_"+str(i))
                        
                        
                        used_RV_boundaries.append(arvBounds1)
                    else:   
                        if rank==-1:  print("ignoring entry of index (zero-indexed) ", i, " as a separate set of RVs, it is paired with the RV of index ", arv)

            
        elif isinstance(forced_P0, float) and isinstance(forced_T0, float):
            if forced_K1=="Fit":
                pos_min = np.append(pos_min, p0K1[0]);   pos_max = np.append(pos_max, p0K1[1])
                ndim+=1
                
                # this is for corner plotting
                try:     p0range = np.concatenate((p0range, np.array([p0K1])))
                except:  p0range = np.array([p0K1])
                p0labels = np.append(p0labels,"K1")
            
            if forced_Vgamma1=="Fit":
                pos_min = np.append(pos_min, p0Vgamma1[0]);   pos_max = np.append(pos_max, p0Vgamma1[1])
                ndim+=1
                
                # this is for corner plotting
                try:     p0range = np.concatenate((p0range, np.array([p0Vgamma1])))
                except:  p0range = np.array([p0Vgamma1])
                p0labels = np.append(p0labels,"Vg1")

        else: raise ValueError


    if sys_arg1 == "ATM" and fit_phot_SED:
        if found_parallax and not ignore_absolute_flux_phot:
            ndim+=1
            pos_min = np.append(pos_min, p0parallax[0]);   pos_max = np.append(pos_max, p0parallax[1])
            p0range = np.concatenate((p0range, np.array([p0parallax])))
            p0labels = np.append(p0labels,"Parallax")

        if forced_Scaling==False:
            ndim+=1
            pos_min = np.append(pos_min, p0scaling[0]);   pos_max = np.append(pos_max, p0scaling[1])
            p0range = np.concatenate((p0range, np.array([p0scaling])))
            p0labels = np.append(p0labels,"Scaling")
        
        if want_R:
            ndim+=1
            pos_min = np.append(pos_min, p0R[0]);   pos_max = np.append(pos_max, p0R[1])
            p0range = np.concatenate((p0range, np.array([p0R])))
            p0labels = np.append(p0labels,"R")
    elif sys_arg1 == "ATM":
        if forced_Scaling==False:
            ndim+=1
            pos_min = np.append(pos_min, p0scaling[0]);   pos_max = np.append(pos_max, p0scaling[1])
            p0range = np.concatenate((p0range, np.array([p0scaling])))
            p0labels = np.append(p0labels,"Scaling")
    
    
    if arg1_is_photometry_only and fit_phot_SED:
        if found_parallax and not ignore_absolute_flux_phot:
            ndim+=1
            pos_min = np.append(pos_min, p0parallax[0]);   pos_max = np.append(pos_max, p0parallax[1])
            try:     p0range = np.concatenate((p0range, np.array([p0parallax])))
            except:  p0range = np.array([p0parallax])
            p0labels = np.append(p0labels,"Parallax")

        if forced_Scaling==False:
            ndim+=1
            pos_min = np.append(pos_min, p0scaling[0]);   pos_max = np.append(pos_max, p0scaling[1])
            p0range = np.concatenate((p0range, np.array([p0scaling])))
            p0labels = np.append(p0labels,"Scaling")
        
        if want_R:
            ndim+=1
            pos_min = np.append(pos_min, p0R[0]);   pos_max = np.append(pos_max, p0R[1])
            p0range = np.concatenate((p0range, np.array([p0R])))
            p0labels = np.append(p0labels,"R")
    elif sys_arg1 == "ATM":
        if forced_Scaling==False:
            ndim+=1
            pos_min = np.append(pos_min, p0scaling[0]);   pos_max = np.append(pos_max, p0scaling[1])
            p0range = np.concatenate((p0range, np.array([p0scaling])))
            p0labels = np.append(p0labels,"Scaling")

elif (starType1.startswith("LL") or starType1.startswith("GG") or starType1.startswith("GL")):
    #Uniform priors over which the variables will be allowed to vary
    ndim = 0
    p0range = np.array([]);   p0labels = np.array([])
    pos_min = np.array([]);   pos_max = np.array([])
    used_RV_boundaries = []


    if sys_arg1 == "ATM":
        ndim+=4
        p0range = np.array([A1_1_boundaries, sigma1_1_boundaries, A1_2_boundaries, sigma1_2_boundaries]);   p0labels = np.array(["A1_1", "sig1_1", "A1_2", "sig1_2"])
        pos_min = np.array([A1_1_boundaries[0], sigma1_1_boundaries[0], A1_2_boundaries[0], sigma1_2_boundaries[0]])
        pos_max = np.array([A1_1_boundaries[1], sigma1_1_boundaries[1], A1_2_boundaries[1], sigma1_2_boundaries[1]])
            

        

    if not (isinstance(forced_P0, float) and isinstance(forced_T0, float)):
        if forced_K1==False:
            for i, (fi, arv, arvBounds1) in enumerate(zip(input_files, share_rv, RV_boundaries1)):
                if arv==-1:
                    # this is to configure the unique RVs in the mcmc
                    pos_min = np.append(pos_min, arvBounds1[0]);   pos_max = np.append(pos_max, arvBounds1[1])
                    ndim+=1 #Number of individual RVs to vary in the mcmc run
                    
                    # this is for corner plotting
                    try:    p0range = np.concatenate((p0range, np.array([arvBounds1])))
                    except: p0range = np.array([arvBounds1])
                    p0labels = np.append(p0labels,"RV1_"+str(i))
                    
                    
                    used_RV_boundaries.append(arvBounds1)
                else:   
                    if rank==-1:  print("ignoring entry of index (zero-indexed) ", i, " as a separate set of RVs, it is paired with the RV of index ", arv)

        
    elif isinstance(forced_P0, float) and isinstance(forced_T0, float):
        if forced_K1=="Fit":
            pos_min = np.append(pos_min, p0K1[0]);   pos_max = np.append(pos_max, p0K1[1])
            ndim+=1
            
            # this is for corner plotting
            try:     p0range = np.concatenate((p0range, np.array([p0K1])))
            except:  p0range = np.array([p0K1])
            p0labels = np.append(p0labels,"K1")
        
        if forced_Vgamma1=="Fit":
            pos_min = np.append(pos_min, p0Vgamma1[0]);   pos_max = np.append(pos_max, p0Vgamma1[1])
            ndim+=1
            
            # this is for corner plotting
            try:     p0range = np.concatenate((p0range, np.array([p0Vgamma1])))
            except:  p0range = np.array([p0Vgamma1])
            p0labels = np.append(p0labels,"Vg1")

    else: raise ValueError



elif starType1=="quadLorentz":
    ndim = 0
    p0range = np.array([]);   p0labels = np.array([])
    pos_min = np.array([]);   pos_max = np.array([])
    used_RV_boundaries = []


    if sys_arg1 == "ATM":
        ndim+=2
        p0range = np.array([A1_1_boundaries, sigma1_1_boundaries]);   p0labels = np.array(["A1_1", "sig1_1"])
        pos_min = np.array([A1_1_boundaries[0], sigma1_1_boundaries[0]])
        pos_max = np.array([A1_1_boundaries[1], sigma1_1_boundaries[1]])
            


    if not (isinstance(forced_P0, float) and isinstance(forced_T0, float)):
        if forced_K1==False:
            for i, (fi, arv, arvBounds1) in enumerate(zip(input_files, share_rv, RV_boundaries1)):
                if arv==-1:
                    # this is to configure the unique RVs in the mcmc
                    pos_min = np.append(pos_min, arvBounds1[0]);   pos_max = np.append(pos_max, arvBounds1[1])
                    ndim+=1 #Number of individual RVs to vary in the mcmc run
                    
                    # this is for corner plotting
                    try:      p0range = np.concatenate((p0range, np.array([arvBounds1])))
                    except:   p0range = np.array([arvBounds1])
                    p0labels = np.append(p0labels,"RV1_"+str(i))
                    
                    
                    used_RV_boundaries.append(arvBounds1)
                else:   
                    if rank==-1:  print("ignoring entry of index (zero-indexed) ", i, " as a separate set of RVs, it is paired with the RV of index ", arv)

        
    elif isinstance(forced_P0, float) and isinstance(forced_T0, float):
        if forced_K1=="Fit":
            pos_min = np.append(pos_min, p0K1[0]);   pos_max = np.append(pos_max, p0K1[1])
            ndim+=1
            
            # this is for corner plotting
            try:     p0range = np.concatenate((p0range, np.array([p0K1])))
            except:  p0range = np.array([p0K1])
            p0labels = np.append(p0labels,"K1")
        
        if forced_Vgamma1=="Fit":
            pos_min = np.append(pos_min, p0Vgamma1[0]);   pos_max = np.append(pos_max, p0Vgamma1[1])
            ndim+=1
            
            # this is for corner plotting
            try:     p0range = np.concatenate((p0range, np.array([p0Vgamma1])))
            except:  p0range = np.array([p0Vgamma1])
            p0labels = np.append(p0labels,"Vg1")
    else: raise ValueError


else: raise ValueError("WD-BASS Error: Star types must be two degenerate stars (Dx) or both be of: GG, LL")



try:    want_extraBB=bool(np.asarray(config_info["extraBB"]))
except: want_extraBB=False
if want_extraBB:  #  note: this is barely tested, if I need this in the future sus it out. I never added in the plotting stuff, only fitting for spec/photometry
	from astropy.modeling import models
	p0BBT = np.asarray(config_info["p0BBT"])
	p0BBR = np.asarray(config_info["p0BBR"])
	for cnt, val in enumerate(p0labels):
		if val.startswith("RV"):
			cnt_start_rvs=cnt
			break
	
	
	new_p0labels, new_p0range, new_pos_min, new_pos_max = [], [], [], [] 
	for cnt, (alab, aran, amn, amx) in enumerate(zip(p0labels, p0range, pos_min, pos_max)):
	    if cnt==cnt_start_rvs: 
	        new_p0labels.append("BBT")
	        new_p0range.append(np.array([p0BBT[0],p0BBT[1]]))
	        new_pos_min.append(p0BBT[0])
	        new_pos_max.append(p0BBT[1])
	        
	        new_p0labels.append("BBR")
	        new_p0range.append(np.array([p0BBR[0],p0BBR[1]]))
	        new_pos_min.append(p0BBR[0])
	        new_pos_max.append(p0BBR[1])
	        
	    new_p0labels.append(alab)
	    new_p0range.append(aran)
	    new_pos_min.append(amn)
	    new_pos_max.append(amx)
	
	p0range, p0labels, pos_min, pos_max = np.asarray(new_p0range), np.asarray(new_p0labels), np.asarray(new_pos_min), np.asarray(new_pos_max)
	
	ndim+=2





psize = pos_max - pos_min
p0 = [pos_min + psize*np.random.rand(ndim) for i in range(nwalkers)]








if fit_phot_SED==False:
    try:
        mask = (wl_all_logg_6p5_7p0 > min_wl_all_files) & (wl_all_logg_6p5_7p0 < max_wl_all_files)
        Teff_all_logg_6p5_7p0 = Teff_all_logg_6p5_7p0[mask];    wl_all_logg_6p5_7p0 = wl_all_logg_6p5_7p0[mask];    flux_all_logg_6p5_7p0 = flux_all_logg_6p5_7p0[mask];    logg_all_logg_6p5_7p0 = logg_all_logg_6p5_7p0[mask]
    except: None

    try:
        mask = (wl_all_logg_lt_7 > min_wl_all_files) & (wl_all_logg_lt_7 < max_wl_all_files)
        Teff_all_logg_lt_7 = Teff_all_logg_lt_7[mask];     wl_all_logg_lt_7 = wl_all_logg_lt_7[mask];     flux_all_logg_lt_7 = flux_all_logg_lt_7[mask];      logg_all_logg_lt_7 = logg_all_logg_lt_7[mask]
    except: None

    try: 
        mask = (wl_all_logg_gteq_7 > min_wl_all_files) & (wl_all_logg_gteq_7 < max_wl_all_files)
        Teff_all_logg_gteq_7 = Teff_all_logg_gteq_7[mask];  wl_all_logg_gteq_7 = wl_all_logg_gteq_7[mask]; flux_all_logg_gteq_7 = flux_all_logg_gteq_7[mask];  logg_all_logg_gteq_7 = logg_all_logg_gteq_7[mask]
    except: None

    try:
        mask = (wl_all_1D > min_wl_all_files) & (wl_all_1D < max_wl_all_files)
        wl_all_1D = wl_all_1D[mask]; flux_all_1D = flux_all_1D[mask]; Teff_all_1D = Teff_all_1D[mask]; logg_all_1D = logg_all_1D[mask]
    except: None

    try:
        mask = (wl_all_logg > min_wl_all_files) & (wl_all_logg < max_wl_all_files)
        Teff_all_logg = Teff_all_logg[mask];   wl_all_logg = wl_all_logg[mask];     flux_all_logg = flux_all_logg[mask];      logg_all_logg = logg_all_logg[mask]
        try: HoverHe_all_logg_DBA = HoverHe_all_logg_DBA[mask]
        except:
            HoverHe_all_logg = HoverHe_all_logg[mask]
    except: None


if len(p0labels) == 1:
    p0labels = np.flip(np.append(p0labels, "Dummy"))
    dummybound = [-1, 1]
    pos_min = np.flip(np.append(pos_min, dummybound[0]))
    pos_max = np.flip(np.append(pos_max, dummybound[-1]))
    p0range = np.flip(np.concatenate((p0range, np.array([dummybound]))),axis=0)
    ndim+=1
    psize = pos_max - pos_min
    p0 = [pos_min + psize*np.random.rand(ndim) for i in range(nwalkers)]




if False:
    if starType1_is_DA:
        @njit
        def return_DAgrids(temperature_star, logg_star):
            if logg_star<6.5:  raise ValueError
            
            #Teff_all = Teff_all_synth;    wl_all = wl_all_synth;    flux_all = flux_all_synth;    logg_all = logg_all_synth
            
            
            #temdiff = temperature_star - unique_Teffs_synth
            #Teff_min=unique_Teffs_synth[npargwhere(temdiff==npamin(temdiff[temdiff>0]))[0][0]]
            #Teff_max=unique_Teffs_synth[npargwhere(temdiff==npamax(temdiff[temdiff<0]))[0][0]]
            
            
            if temperature_star==4000: Teff_min=4000.0; Teff_max=4250.0
            elif temperature_star==40000: Teff_min=35000.0; Teff_max=40000.0
            else:
                ti = np.searchsorted(unique_Teffs_synth, temperature_star)
                Teff_min = unique_Teffs_synth[ti - 1]
                Teff_max = unique_Teffs_synth[ti]
                    
            ## then find the nearest 2 loggs
            #list_search = [6.5,7,7.5,8,8.5,9]
            #minval=10000;   maxval=-10000
                
            #for logg_opts in list_search:
            #    if logg_opts-logg_star<np.abs(logg_opts-maxval):    maxval = logg_opts
            #    if logg_star-logg_opts>0:   minval = logg_opts
            
            
            if logg_star==6.5: minval=6.5; maxval=7.0
            elif logg_star==9: minval=8.5; maxval=9.0
            else:
                logg_grid = np.array([6.5, 7.0, 7.5, 8.0, 8.5, 9.0])
                gi = np.searchsorted(logg_grid, logg_star)
                minval = logg_grid[gi - 1]
                maxval = logg_grid[gi]
                
                
            mask_logg = (logg_all_synth<=maxval) & (logg_all_synth>=minval) & (Teff_all_synth<=Teff_max) & (Teff_all_synth>=Teff_min)
                
                
            #if len(npunique(Teff_all_synth[mask_logg]))==3:
            #    Grav1_N = logg_all[mask_logg];    wl_all1_N=wl_all[mask_logg];    flux1_N=flux_all[mask_logg];    Teff1_N=Teff_all_synth[mask_logg]
            #    un_teffs = npunique(Teff1_N)
            #    if temperature_star<un_teffs[1]:   newmask = (Teff1_N!=un_teffs[2])
            #    else:   newmask = (Teff1_N!=un_teffs[0])
            #        
            #    return Grav1_N[newmask], wl_all1_N[newmask], flux1_N[newmask], Teff1_N[newmask]
            
            return logg_all_synth[mask_logg], wl_all_synth[mask_logg], flux_all_synth[mask_logg], Teff_all_synth[mask_logg]



if starType1_is_DA: ## claude speedup
    # ---------------------------------------------------------------------------
    # STEP 1: cheap bracket-finder (this is your original logic, minus the mask)
    # Stays @njit since it's pure scalar/array-search work, no fancy indexing.
    # ---------------------------------------------------------------------------
    @njit
    def _find_DA_bracket(temperature_star, logg_star):
        if logg_star < 6.5:
            raise ValueError

        if temperature_star == 4000:
            Teff_min = 4000.0; Teff_max = 4250.0
        elif temperature_star == 40000:
            Teff_min = 35000.0; Teff_max = 40000.0
        else:
            ti = np.searchsorted(unique_Teffs_synth, temperature_star)
            Teff_min = unique_Teffs_synth[ti - 1]
            Teff_max = unique_Teffs_synth[ti]


        if logg_star == 6.5:
            minval = 6.5; maxval = 7.0
        elif logg_star == 9:
            minval = 8.5; maxval = 9.0
        else:
            logg_grid = np.array([6.5, 7.0, 7.5, 8.0, 8.5, 9.0])
            gi = np.searchsorted(logg_grid, logg_star)
            minval = logg_grid[gi - 1]
            maxval = logg_grid[gi]

        return Teff_min, Teff_max, minval, maxval


    # ---------------------------------------------------------------------------
    # STEP 2: build the lookup table ONCE, for every possible bracket.
    # This does the expensive masking/copying that used to happen on every call.
    # Plain Python (not njit) — dict-of-tuples-of-arrays isn't numba-friendly,
    # and it only needs to run once so speed here doesn't matter.
    # ---------------------------------------------------------------------------
    def build_DA_grid_lookup():
        lookup = {}
        logg_grid = np.array([6.5, 7.0, 7.5, 8.0, 8.5, 9.0])

        # Build the same set of Teff brackets that _find_DA_bracket can produce,
        # including the two special-cased edge brackets (4000/40000).
        teff_bracket_list = [(4000.0, 4250.0), (35000.0, 40000.0)]
        for i in range(len(unique_Teffs_synth) - 1):
            teff_bracket_list.append((unique_Teffs_synth[i], unique_Teffs_synth[i + 1]))

        # Build the same set of logg brackets, including the two special-cased edges.
        logg_bracket_list = [(6.5, 7.0), (8.5, 9.0)]
        for j in range(len(logg_grid) - 1):
            logg_bracket_list.append((logg_grid[j], logg_grid[j + 1]))

        # Dedupe (the edge cases overlap with the general loop's first/last bins)
        teff_bracket_list = list(set(teff_bracket_list))
        logg_bracket_list = list(set(logg_bracket_list))

        for Tmin, Tmax in teff_bracket_list:
            for gmin, gmax in logg_bracket_list:
                mask = (
                    (logg_all_synth <= gmax) & (logg_all_synth >= gmin) &
                    (Teff_all_synth <= Tmax) & (Teff_all_synth >= Tmin)
                )
                lookup[(Tmin, Tmax, gmin, gmax)] = (
                    logg_all_synth[mask],
                    wl_all_synth[mask],
                    flux_all_synth[mask],
                    Teff_all_synth[mask],
                )
        return lookup


    # ---------------------------------------------------------------------------
    # STEP 3: thin wrapper with the ORIGINAL name/signature.
    # Call sites elsewhere in your code (e.g. inside lnlike) need NO changes.
    # ---------------------------------------------------------------------------
    def return_DAgrids(temperature_star, logg_star):
        Teff_min, Teff_max, minval, maxval = _find_DA_bracket(temperature_star, logg_star)
        return DA_GRID_LOOKUP[(Teff_min, Teff_max, minval, maxval)]


    if False:
        # ---------------------------------------------------------------------------
        # Build the lookup table ONCE at import/setup time, before the MCMC run starts.
        # ---------------------------------------------------------------------------
        import time
        t1=time.time()
        DA_GRID_LOOKUP = build_DA_grid_lookup()



        # ------------------------------------------------------------
        # One-time sanity check + timing — compare old vs new
        # ------------------------------------------------------------

        T_tests = np.linspace(4000, 40000, 50)
        logg_tests = np.linspace(6.5, 9.0, 20)

        old_times = []
        new_times = []

        n_success = 0
        n_fail = 0

        for T_test in T_tests:
            for logg_test in logg_tests:
                try:
                    # Time OLD implementation
                    t0 = time.perf_counter()
                    old = return_DAgrids_ORIGINAL(T_test, logg_test)
                    old_time = time.perf_counter() - t0

                    # Time NEW implementation
                    t0 = time.perf_counter()
                    new = return_DAgrids(T_test, logg_test)
                    new_time = time.perf_counter() - t0

                    # Sanity check
                    assert np.allclose(old[0], new[0])
                    assert np.allclose(old[3], new[3])

                    old_times.append(old_time)
                    new_times.append(new_time)
                    n_success += 1

                except Exception as e:
                    print(T_test, logg_test, e)
                    n_fail += 1


        # ------------------------------------------------------------
        # Timing summary
        # ------------------------------------------------------------

        old_times = np.array(old_times)
        new_times = np.array(new_times)

        print("\n--- Sanity check ---")
        print(f"Successful: {n_success}")
        print(f"Failed:     {n_fail}")

        print("\n--- Total execution time ---")
        print(f"OLD: {old_times.sum():.4f} s")
        print(f"NEW: {new_times.sum():.4f} s")

        print("\n--- Per-lookup execution time ---")
        print(f"OLD mean:   {old_times.mean() * 1e3:.4f} ms")
        print(f"NEW mean:   {new_times.mean() * 1e3:.4f} ms")

        print(f"OLD median: {np.median(old_times) * 1e3:.4f} ms")
        print(f"NEW median: {np.median(new_times) * 1e3:.4f} ms")

        print("\n--- Speedup ---")
        print(f"Mean speedup:   {old_times.mean() / new_times.mean():.2f}x")
        print(f"Median speedup: {np.median(old_times) / np.median(new_times):.2f}x")

        raise ValueError


    DA_GRID_LOOKUP = build_DA_grid_lookup()








if starType1=="ELM":
    @njit
    def return_ELMgrids(temperature_star, logg_star):
        if logg_star>=4:
            Teff_all = Teff_all_logg;    wl_all = wl_all_logg;    flux_all = flux_all_logg;    logg_all = logg_all_logg
                
            #temdiff = temperature_star - unique_Teff
            #Teff_min=unique_Teff[npargwhere(temdiff==npamin(temdiff[temdiff>0]))[0][0]]
            #Teff_max=unique_Teff[npargwhere(temdiff==npamax(temdiff[temdiff<0]))[0][0]]
            
            if temperature_star==4000: Teff_min=4000.0; Teff_max=4250.0
            elif temperature_star==40000: Teff_min=35000.0; Teff_max=40000.0
            else:
                ti = np.searchsorted(unique_Teff, temperature_star)
                Teff_min = unique_Teff[ti - 1]
                Teff_max = unique_Teff[ti]
                
        else: raise ValueError
                
                
        
        if logg_star==4.0: minval=4.0; maxval=4.25
        elif logg_star==9.5: minval=9.25; maxval=9.5
        else:
            logg_grid = np.array([4.0, 4.25, 4.5, 4.75, 5, 5.25, 5.5, 5.75, 6, 6.25, 6.5, 6.75, 7, 7.25, 7.5, 7.75, 8, 8.25, 8.5, 8.75, 9, 9.25, 9.5])
            gi = np.searchsorted(logg_grid, logg_star)
            minval = logg_grid[gi - 1]
            maxval = logg_grid[gi]
        
        
            
            
        mask_logg = (logg_all<=maxval) & (logg_all>=minval) & (Teff_all<=Teff_max) & (Teff_all>=Teff_min)
            
            
        Grav1_N = logg_all[mask_logg];    wl_all1_N=wl_all[mask_logg];    flux1_N=flux_all[mask_logg];    Teff1_N=Teff_all[mask_logg]
            
            
        if len(npunique(Teff1_N))==3:
            un_teffs = npunique(Teff1_N)
            if temperature_star<un_teffs[1]:   newmask = (Teff1_N!=un_teffs[2])
            else:   newmask = (Teff1_N!=un_teffs[0])
                
            Grav1_N, wl_all1_N, flux1_N, Teff1_N = Grav1_N[newmask], wl_all1_N[newmask], flux1_N[newmask], Teff1_N[newmask]
            
        return Grav1_N, wl_all1_N, flux1_N, Teff1_N


if starType1=="DB":
    @njit
    def return_DBgrids(temperature_star, logg_star):
        # find nearest Teff in models in the DA/DBA/DC grid, then take the two for interpolation limits
        minval=10000;   maxval=-10000
        if logg_star>=7.5 and logg_star<8: minval=7.5; maxval=8
        elif logg_star>=8 and logg_star<8.5: minval=8; maxval=8.5
        elif logg_star>=8.5 and logg_star<=9: minval=8.5; maxval=9
        elif logg_star<7.5: raise ValueError("Minimum logg for grid is 7.5. You attempted with " + str(logg_star))
        else: print(logg_star); print(logg_star); print(logg_star);  raise ValueError
    
    
        Teff_all = Teff_all_logg;  wl_all = wl_all_logg;     flux_all = flux_all_logg;      logg_all = logg_all_logg
    
    

        mask_logg = (logg_all<=maxval) & (logg_all>=minval)
        Grav_N = logg_all[mask_logg];    wl_all_N=wl_all[mask_logg];    flux_N=flux_all[mask_logg];    Teff_N=Teff_all[mask_logg]
    
    
        unique_Teffs_DC=npunique(Teff_N)
    
        temdiff = temperature_star - unique_Teffs_DC
        Teff_min=unique_Teffs_DC[npargwhere(temdiff==npamin(temdiff[temdiff>0]))[0][0]]
        Teff_max=unique_Teffs_DC[npargwhere(temdiff==npamax(temdiff[temdiff<0]))[0][0]]
    
    
        mask_logg_then_T = (Teff_N<=Teff_max) & (Teff_N>=Teff_min)
    
    
        if len(Grav_N[mask_logg_then_T])==0:
            raise ValueError("ERROR - Grid of DBA/DB/DC")
    
        Grav1_N = Grav_N[mask_logg_then_T];    wl_all1_N=wl_all_N[mask_logg_then_T];    flux1_N=flux_N[mask_logg_then_T];    Teff1_N=Teff_N[mask_logg_then_T]
        return Grav1_N, wl_all1_N, flux1_N, Teff1_N


if starType1=="DBA" or starType1.startswith("sd"):
    @njit
    def return_DBAgrids(temperature_star, logg_star, HoverHestar):
        # find nearest Teff in models in the DA/DBA/DC grid, then take the two for interpolation limits
        if starType1=="DBA":
            minval=10000;   maxval=-10000
            if logg_star>=7.5 and logg_star<8: minval=7.5; maxval=8
            elif logg_star>=8 and logg_star<8.5: minval=8; maxval=8.5
            elif logg_star>=8.5 and logg_star<=9: minval=8.5; maxval=9
            elif logg_star<7.5: raise ValueError("Minimum logg for grid is 7.5. You attempted with " + str(logg_star))
            else: print(logg_star); print(logg_star); print(logg_star);  raise ValueError
        
        
            if HoverHestar>=2 and HoverHestar<=5: HoverHe_min=2; HoverHe_max=5
            elif HoverHestar>=5 and HoverHestar<=8: HoverHe_min=5; HoverHe_max=8
            elif HoverHestar>=8 and HoverHestar<=30: HoverHe_min=8; HoverHe_max=30
            else: print(HoverHestar);  print(HoverHestar);  raise ValueError
        
            mask_logg = (logg_all_logg<=maxval) & (logg_all_logg>=minval) & (HoverHe_all_logg_DBA>=HoverHe_min) & (HoverHe_all_logg_DBA<=HoverHe_max)
            Grav_N = logg_all_logg[mask_logg];    wl_all_N=wl_all_logg[mask_logg];    flux_N=flux_all_logg[mask_logg];    Teff_N=Teff_all_logg[mask_logg];     HoverHe_N = HoverHe_all_logg_DBA[mask_logg]
        
        
            unique_Teffs_DBA=npunique(Teff_N)
    
            temdiff = temperature_star - unique_Teffs_DBA
            if npamax(temdiff)>0:    Teff_min=unique_Teffs_DBA[npargwhere(temdiff==npamin(temdiff[temdiff>0]))[0][0]]
            else: raise ValueError("DB grid temperature grid out of bounds")
            if npamin(temdiff)<0:    Teff_max=unique_Teffs_DBA[npargwhere(temdiff==npamax(temdiff[temdiff<0]))[0][0]]
            else: raise ValueError("DB grid temperature grid out of bounds")
        
        
            mask_logg_then_T = (Teff_N<=Teff_max) & (Teff_N>=Teff_min)
        
        
            if len(Grav_N[mask_logg_then_T])==0:   raise ValueError("ERROR - Grid of DBA/DB/DC")
        
            return Grav_N[mask_logg_then_T], wl_all_N[mask_logg_then_T], flux_N[mask_logg_then_T], Teff_N[mask_logg_then_T], HoverHe_N[mask_logg_then_T]
        
        
        else:
            Teff_min = unique_Teff[unique_Teff<=temperature_star][-1]
            Teff_max = unique_Teff[unique_Teff>=temperature_star][0]
            logg_min = unique_logg[unique_logg<=logg_star][-1]
            logg_max = unique_logg[unique_logg>=logg_star][0]
            HoverHe_min = unique_HoverHe[unique_HoverHe<=HoverHestar][-1]
            HoverHe_max = unique_HoverHe[unique_HoverHe>=HoverHestar][0]
        
        
            mask = (Teff_all_logg<=Teff_max) & (Teff_all_logg>=Teff_min)  &  (logg_all_logg<=logg_max) & (logg_all_logg>=logg_min)  &  (HoverHe_all_logg<=HoverHe_max) & (HoverHe_all_logg>=HoverHe_min)
        
            if len(logg_all_logg[mask])==0:   raise ValueError("ERROR - Grid of subdwarfs")
        
            return logg_all_logg[mask], wl_all_logg[mask], flux_all_logg[mask], Teff_all_logg[mask], HoverHe_all_logg[mask]
    
    
    
    
if starType1=="DC":
    @njit
    def return_DCgrids(temperature_star, logg_star):
        # find nearest Teff in models in the DA/DBA/DC grid, then take the two for interpolation limits
        minval=10000;   maxval=-10000
        if logg_star>=7.5 and logg_star<8: minval=7.5; maxval=8
        elif logg_star>=8 and logg_star<8.5: minval=8; maxval=8.5
        elif logg_star>=8.5 and logg_star<=9: minval=8.5; maxval=9
        elif logg_star<7.5: raise ValueError("Minimum logg for grid is 7.5. You attempted with " + str(logg_star))
        else: print(logg_star); print(logg_star); print(logg_star);  raise ValueError
    
    
    
        Teff_all = Teff_all_logg;  wl_all = wl_all_logg;     flux_all = flux_all_logg;      logg_all = logg_all_logg
    
    

        mask_logg = (logg_all<=maxval) & (logg_all>=minval)
        Grav_N = logg_all[mask_logg];    wl_all_N=wl_all[mask_logg];    flux_N=flux_all[mask_logg];    Teff_N=Teff_all[mask_logg]
    
    
        unique_Teffs_DC=npunique(Teff_N)
    
        temdiff = temperature_star - unique_Teffs_DC
        Teff_min=unique_Teffs_DC[npargwhere(temdiff==npamin(temdiff[temdiff>0]))[0][0]]
        Teff_max=unique_Teffs_DC[npargwhere(temdiff==npamax(temdiff[temdiff<0]))[0][0]]
    
    
        mask_logg_then_T = (Teff_N<=Teff_max) & (Teff_N>=Teff_min)
    
    
        if len(Grav_N[mask_logg_then_T])==0:
            raise ValueError("ERROR - Grid of DBA/DB/DC")
    
        Grav1_N = Grav_N[mask_logg_then_T];    wl_all1_N=wl_all_N[mask_logg_then_T];    flux1_N=flux_N[mask_logg_then_T];    Teff1_N=Teff_N[mask_logg_then_T]
        return Grav1_N, wl_all1_N, flux1_N, Teff1_N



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


@njit
def make_grid_finer(wl_grid, ref_wl, model_spectrum):
    delta_wl_max_min = wl_grid[-1] - wl_grid[0]  # because I did npunique above, the wl_grid is ordered, so the first element is the min and the last element is the max 
    
    if ref_wl>6500:     fine_grid=nplinspace(wl_grid[0],wl_grid[-1],int((delta_wl_max_min)*50)) # 0.02AA spacing
    elif ref_wl>4500:   fine_grid=nplinspace(wl_grid[0],wl_grid[-1],int((delta_wl_max_min)*33)) # 0.03AA spacing
    elif ref_wl>4200:   fine_grid=nplinspace(wl_grid[0],wl_grid[-1],int((delta_wl_max_min)*20)) # 0.05AA spacing
    else:               fine_grid=nplinspace(wl_grid[0],wl_grid[-1],int((delta_wl_max_min)*10)) # 0.1AA spacing
    
    return fine_grid, interp(fine_grid, wl_grid, model_spectrum)


@njit
def return_model_spectrum_Billinear(wl_all1_N, ref_wl, cut_limits_min, cut_limits_max, Grav1_N, flux1_N, Teff1_N, temperature_star, logg_star):
    if ref_wl>6000:    excess_slack=9.85 # angstroms to allow variation with RV of star. Here, Halpha goes +-450kms-1. Increase this if RV diff larger (remember you need some excess for convolution)
    else:  excess_slack=7.3 # angstroms to allow variation with RV of star. Here, Hbeta goes +-450kms-1. Increase this if RV diff larger (remember you need some excess for convolution)
    
    mask_logg_wl = ((wl_all1_N > ref_wl+cut_limits_min-excess_slack) & (wl_all1_N < ref_wl+cut_limits_max+excess_slack))
    Grav_N_N = Grav1_N[mask_logg_wl];   wl_all_N_N=wl_all1_N[mask_logg_wl];    flux_N_N=flux1_N[mask_logg_wl];    Teff_N_N=Teff1_N[mask_logg_wl]
    
    
    wl_grid = npunique(wl_all_N_N)
    T0, T1 = two_unique_values(Teff_N_N)
    G0, G1 = two_unique_values(Grav_N_N)
    
    maskT0 = Teff_N_N==T0
    maskT1 = Teff_N_N==T1
    maskG0 = Grav_N_N==G0
    maskG1 = Grav_N_N==G1
    
    
    model_spectrum = (flux_N_N[maskT0 & maskG0] * (T1 - temperature_star) * (G1 - logg_star) +           flux_N_N[maskT1 & maskG0] * (temperature_star - T0) * (G1 - logg_star) +            flux_N_N[maskT0 & maskG1] * (T1 - temperature_star) * (logg_star - G0) +            flux_N_N[maskT1 & maskG1] * (temperature_star - T0) * (logg_star - G0)           ) / ((T1 - T0) * (G1 - G0))
    
    
    fine_grid, model_spectrum = make_grid_finer(wl_grid, ref_wl, model_spectrum)
    return fine_grid, model_spectrum
    

if not starType1_is_DA and starType1!="ELM":
    def trilinear_interpolation(wavelengths_model, temps_model, loggs_model, HoverHes_model, fluxes_model, t_star, logg_star, HoverHe_star):
        # interpolate for a model at the reference wavelength with this mcmc interation    
        unique_Ts, unique_Gs, unique_HoverHes = npunique(temps_model), npunique(loggs_model), npunique(HoverHes_model)
        
        Temp_d = (t_star-unique_Ts[0]) / (unique_Ts[1]-unique_Ts[0])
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
        
        
        flux000 = fluxes_model[(temps_model==unique_Ts[0]) & (loggs_model==unique_Gs[0]) & (HoverHes_model==unique_HoverHes[0])]
        flux001 = fluxes_model[(temps_model==unique_Ts[0]) & (loggs_model==unique_Gs[0]) & (HoverHes_model==unique_HoverHes[1])]
        flux010 = fluxes_model[(temps_model==unique_Ts[0]) & (loggs_model==unique_Gs[1]) & (HoverHes_model==unique_HoverHes[0])]
        flux011 = fluxes_model[(temps_model==unique_Ts[0]) & (loggs_model==unique_Gs[1]) & (HoverHes_model==unique_HoverHes[1])]
        
        flux100 = fluxes_model[(temps_model==unique_Ts[1]) & (loggs_model==unique_Gs[0]) & (HoverHes_model==unique_HoverHes[0])]
        flux101 = fluxes_model[(temps_model==unique_Ts[1]) & (loggs_model==unique_Gs[0]) & (HoverHes_model==unique_HoverHes[1])]
        flux110 = fluxes_model[(temps_model==unique_Ts[1]) & (loggs_model==unique_Gs[1]) & (HoverHes_model==unique_HoverHes[0])]
        flux111 = fluxes_model[(temps_model==unique_Ts[1]) & (loggs_model==unique_Gs[1]) & (HoverHes_model==unique_HoverHes[1])]
        
        
        
        c00 = flux000 * (1-Temp_d)  +  flux100*Temp_d
        c01 = flux001 * (1-Temp_d)  +  flux101*Temp_d
        c10 = flux010 * (1-Temp_d)  +  flux110*Temp_d
        c11 = flux011 * (1-Temp_d)  +  flux111*Temp_d
        
        
        c0 = c00*(1-logg_d) + (c10*logg_d)
        c1 = c01*(1-logg_d) + (c11*logg_d)
        
        c = c0*(1-HoverHe_d) + c1*HoverHe_d
        
        
        return c


if starType1=="DBA":
    #@njit
    # temperature grid for DBs is irregular. __________DON'T try to speed it up and accept the griddata way___________
    def return_model_spectrum_DBA(wl_all1_N, ref_wl, cut_limits_min, cut_limits_max, Grav1_N, flux1_N, Teff1_N, HoverHe1_N, temperature_star, logg_star, HoverHe_star):
        if ref_wl>6000:    excess_slack=10 # angstroms to allow variation with RV of star. Here, Halpha goes +-450kms-1. Increase this if RV diff larger
        else:  excess_slack=7.5 # angstroms to allow variation with RV of star. Here, Hbeta goes +-500kms-1. Increase this if RV diff larger
        
        mask_logg_wl = ((wl_all1_N > ref_wl+cut_limits_min-excess_slack) & (wl_all1_N < ref_wl+cut_limits_max+excess_slack))
        Grav_N_N = Grav1_N[mask_logg_wl];   wl_all_N_N=wl_all1_N[mask_logg_wl];    flux_N_N=flux1_N[mask_logg_wl];    Teff_N_N=Teff1_N[mask_logg_wl];    HoverHe_N_N = HoverHe1_N[mask_logg_wl]
        
        
        
        
        # interpolate for a model at the reference wavelength with this mcmc interation    
        wl_grid, unique_Ts, unique_Gs, unique_HoverHes = npunique(wl_all_N_N), npunique(Teff_N_N), npunique(Grav_N_N), npunique(HoverHe_N_N)
        
        
        model_spectrum=griddata(np.array([Teff_N_N, wl_all_N_N, Grav_N_N, HoverHe_N_N]).T, flux_N_N, np.array([np.full((len(wl_grid),),temperature_star), wl_grid, np.full((len(wl_grid),),logg_star), np.full((len(wl_grid),),HoverHe_star)]).T, method="linear")
        
        wl_min = wl_grid[0]
        wl_max = wl_grid[-1]
        
        if ref_wl>6500:     fine_grid=nplinspace(wl_min,wl_max,int((wl_max - wl_min)*10)) # 0.1AA spacing
        elif ref_wl>4500:   fine_grid=nplinspace(wl_min,wl_max,int((wl_max - wl_min)*10)) # 0.1AA spacing
        elif ref_wl>4200:   fine_grid=nplinspace(wl_min,wl_max,int((wl_max - wl_min)*10)) # 0.1AA spacing
        else:               fine_grid=nplinspace(wl_min,wl_max,int((wl_max - wl_min)*10)) # 0.1AA spacing
        
        model_spectrum=interp(fine_grid, wl_grid, model_spectrum)
        
        return fine_grid, model_spectrum
    

if starType1.startswith("sd"):
    @njit
    def return_model_spectrum_subdwarf(wl_all1_N, ref_wl, cut_limits_min, cut_limits_max, Grav1_N, flux1_N, Teff1_N, HoverHe1_N, temperature_star, logg_star, HoverHe_star):
        if ref_wl>6000:    excess_slack=10 # angstroms to allow variation with RV of star. Here, Halpha goes +-450kms-1. Increase this if RV diff larger
        else:  excess_slack=7.5 # angstroms to allow variation with RV of star. Here, Hbeta goes +-500kms-1. Increase this if RV diff larger
        
        mask_logg_wl = ((wl_all1_N > ref_wl+cut_limits_min-excess_slack) & (wl_all1_N < ref_wl+cut_limits_max+excess_slack))
        Grav_N_N = Grav1_N[mask_logg_wl];   wl_all_N_N=wl_all1_N[mask_logg_wl];    flux_N_N=flux1_N[mask_logg_wl];    Teff_N_N=Teff1_N[mask_logg_wl];    HoverHe_N_N = HoverHe1_N[mask_logg_wl]
        
        
        # interpolate for a model at the reference wavelength with this mcmc interation    
        wl_grid, unique_Ts, unique_Gs, unique_HoverHes = npunique(wl_all_N_N), npunique(Teff_N_N), npunique(Grav_N_N), npunique(HoverHe_N_N)
        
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
        
        
        
        mask_Ts_equal_uniqueT0 = Teff_N_N==unique_Ts[0]
        mask_Ts_equal_uniqueT1 = Teff_N_N==unique_Ts[1]
        mask_Gs_equal_uniqueG0 = Grav_N_N==unique_Gs[0]
        mask_Gs_equal_uniqueG1 = Grav_N_N==unique_Gs[1]
        mask_Hs_equal_uniqueH0 = HoverHe_N_N==unique_HoverHes[0]
        mask_Hs_equal_uniqueH1 = HoverHe_N_N==unique_HoverHes[1]
        
        
        
        c00 = flux_N_N[mask_Ts_equal_uniqueT0 & mask_Gs_equal_uniqueG0 & mask_Hs_equal_uniqueH0]   * (1-Temp_d)  +  flux_N_N[mask_Ts_equal_uniqueT1 & mask_Gs_equal_uniqueG0 & mask_Hs_equal_uniqueH0] *Temp_d
        c01 = flux_N_N[mask_Ts_equal_uniqueT0 & mask_Gs_equal_uniqueG0 & mask_Hs_equal_uniqueH1]   * (1-Temp_d)  +  flux_N_N[mask_Ts_equal_uniqueT1 & mask_Gs_equal_uniqueG0 & mask_Hs_equal_uniqueH1] *Temp_d
        c10 = flux_N_N[mask_Ts_equal_uniqueT0 & mask_Gs_equal_uniqueG1 & mask_Hs_equal_uniqueH0]   * (1-Temp_d)  +  flux_N_N[mask_Ts_equal_uniqueT1 & mask_Gs_equal_uniqueG1 & mask_Hs_equal_uniqueH0] *Temp_d
        c11 = flux_N_N[mask_Ts_equal_uniqueT0 & mask_Gs_equal_uniqueG1 & mask_Hs_equal_uniqueH1]   * (1-Temp_d)  +  flux_N_N[mask_Ts_equal_uniqueT1 & mask_Gs_equal_uniqueG1 & mask_Hs_equal_uniqueH1] *Temp_d
        
        
        c0 = c00*(1-logg_d) + (c10*logg_d)
        c1 = c01*(1-logg_d) + (c11*logg_d)
        
        model_spectrum = c0*(1-HoverHe_d) + c1*HoverHe_d
        
        
        fine_grid=nplinspace(wl_grid[0],wl_grid[-1],int((wl_grid[-1] - wl_grid[0])*10)) # 0.1AA spacing
        model_spectrum=interp(fine_grid, wl_grid, model_spectrum)
        
        
        return fine_grid, model_spectrum



if fit_phot_SED and (forced_Scaling=="WD" or forced_Scaling=="ELM"):
    install_path = os.environ['WD_BASS_INSTALL_DIR']
    loaded_Althaus = np.load(install_path + "/saved_MTR/Althaus_2013_full_nomasses.npy")
    loaded_Istrate = np.load(install_path + "/saved_MTR/Istrate_Z0p02_diffusion_nomasses.npy")
    loaded_CO = np.load(install_path + "/saved_MTR/table_valuesCO.npy")

    if forced_Scaling=="ELM":
        temp_all_logg = np.round(loaded_Althaus[1]/4,1)*4
        
        if npamin(p0logg1)<npamin(temp_all_logg): raise ValueError("For ELM with the Althaus grid, the logg is too low. Minimum logg is", npamin(temp_all_logg))



param_index = {label: i for i, label in enumerate(p0labels)}

RV_in_labels = False
if "RV1_0" in p0labels:         num_start_RVs = npargwhere(p0labels=="RV1_0")[0][0];  RV_in_labels = True
elif "RV1_1" in p0labels:       num_start_RVs = npargwhere(p0labels=="RV1_1")[0][0];  RV_in_labels = True
elif "RV1_2" in p0labels:       num_start_RVs = npargwhere(p0labels=="RV1_2")[0][0];  RV_in_labels = True
elif "RV1_3" in p0labels:       num_start_RVs = npargwhere(p0labels=="RV1_3")[0][0];  RV_in_labels = True
elif "RV1_4" in p0labels:       num_start_RVs = npargwhere(p0labels=="RV1_4")[0][0];  RV_in_labels = True

if RV_in_labels:
    num_end_RVs=len(p0labels)
    for cn, i in enumerate(p0labels):
        if cn>num_start_RVs and not "RV" in i:
            num_end_RVs = cn
            break


PARAM_IDX = {
    "T1":        param_index.get("T1"),
    "logg1":     param_index.get("logg1"),
    "H/He1":     param_index.get("H/He1"),
    "K1":        param_index.get("K1"),
    "Vg1":       param_index.get("Vg1"),
    "Scaling":   param_index.get("Scaling"),
    "Parallax":  param_index.get("Parallax"),
    "R":         param_index.get("R"),
    "Dummy":     param_index.get("Dummy"),
    "BBT":       param_index.get("BBT"),
    "BBR":       param_index.get("BBR"),
}

IDX_T1        = PARAM_IDX["T1"];     IDX_logg1     = PARAM_IDX["logg1"];   IDX_HoverHe1  = PARAM_IDX["H/He1"];     IDX_K1        = PARAM_IDX["K1"]
IDX_Vg1       = PARAM_IDX["Vg1"];    IDX_Scaling   = PARAM_IDX["Scaling"]; IDX_Parallax  = PARAM_IDX["Parallax"];  IDX_R         = PARAM_IDX["R"]
IDX_Dummy     = PARAM_IDX["Dummy"];  IDX_BBT       = PARAM_IDX["BBT"];     IDX_BBR       = PARAM_IDX["BBR"]

if IDX_T1 is None: IDX_T1=-1
if IDX_logg1 is None: IDX_logg1=-1
if IDX_HoverHe1 is None: IDX_HoverHe1=-1
if IDX_K1 is None: IDX_K1=-1
if IDX_Vg1 is None: IDX_Vg1=-1
if IDX_Scaling is None: IDX_Scaling=-1
if IDX_Parallax is None: IDX_Parallax=-1
if IDX_R is None: IDX_R=-1
if IDX_Dummy is None: IDX_Dummy=-1
if IDX_BBT is None: IDX_BBT=-1
if IDX_BBR is None: IDX_BBR=-1


if is_config_info_given:
    last_label_has_RV = "RV" in p0labels[-1]
    use_forced_orbit = isinstance(forced_P0, float) and isinstance(forced_T0, float)


@njit(fastmath=True)
def chisq_block(flux, model, err):
    w_=1/np_square(err)
    off = np.sum(w_ * (flux - model)) / np.sum(w_)
    model+=off
    return -0.5*np.sum(np_square(flux-model) / np_square(err))





#Test that next step falls within boundaries allowed by the priors
def lnprior(theta, arguments):
    #input_files, share_rv, reference_wl, cut_Ha_all, normaliseHa_all, normalised_wavelength, normalised_flux, normalised_err,  inp_resolution, used_RV_boundaries, HJD_values, sigma_clip, the_unique_wavelengths, spec1wl, spec1flux, input_files = arguments
    #_, _, _, _, _, _, _, _, _, used_RV_boundaries, _, _, _, _, _, _ = arguments
    used_RV_boundaries = arguments[9]
    
    
    
    if IDX_T1>=0 and not (p0T1[0]<theta[IDX_T1]<p0T1[1]): return minus_npinf
    if IDX_logg1>=0 and not (p0logg1[0]<theta[IDX_logg1]<p0logg1[1]): return minus_npinf
    if IDX_HoverHe1>=0 and not (p0HoverHe1[0]<theta[IDX_HoverHe1]<p0HoverHe1[1]): return minus_npinf
    if IDX_Scaling>=0 and not (p0scaling[0]<theta[IDX_Scaling]<p0scaling[1]): return minus_npinf
    if IDX_R>=0 and not (p0R[0]<theta[IDX_R]<p0R[1]): return minus_npinf
    if IDX_Dummy>=0 and not (dummybound[0]<theta[IDX_Dummy]<dummybound[1]): return minus_npinf
        
    
    if want_extraBB:
        if IDX_BBT>=0 and not (p0BBT[0]<theta[IDX_BBT]<p0BBT[1]): return minus_npinf 
        if IDX_BBR>=0 and not (p0BBR[0]<theta[IDX_BBR]<p0BBR[1]): return minus_npinf 
    
    
    
    if not arg1_is_photometry_only:
        if not use_forced_orbit:
            if last_label_has_RV: RV=theta[num_start_RVs:]
            else: RV=theta[num_start_RVs:num_end_RVs]#;  Scaling=theta[-1]
        
    
            #for anRV, anRVbound in zip(RV,used_RV_boundaries):  # go through all individual RVs and make sure they are in boundaries
            #    if not anRVbound[0] < anRV < anRVbound[1]:        return minus_npinf
            
            if np.any((RV < used_RV_boundaries[:,0]) | (RV > used_RV_boundaries[:,1])):
                return minus_npinf
        else:
            if IDX_Vg1>=0: mcmc_Vgamma1 = theta[IDX_Vg1]
            if IDX_K1>=0: mcmc_K1 = theta[IDX_K1]
            
            if forced_K1=="Fit":
                if forced_Vgamma1=="Fit":
                    if not (p0K1[0] < mcmc_K1 < p0K1[1] and p0Vgamma1[0] < mcmc_Vgamma1 < p0Vgamma1[1]):    return minus_npinf
                else:
                    if not p0K1[0] < mcmc_K1 < p0K1[1]:       return minus_npinf
            
            if forced_K1!="Fit" and forced_Vgamma1=="Fit":
                if not p0Vgamma1[0] < mcmc_Vgamma1 < p0Vgamma1[1]:    return minus_npinf
        
    
    if IDX_Parallax>=0:
        if theta[IDX_Parallax]<=0: return minus_npinf
        return np.log(1.0/(npsqrt(2*np_pi)*plax_unc))-0.5*(theta[IDX_Parallax]-plax)**2/plax_unc**2
    return 0.0
    


KERNEL_CACHE = {}
star1_DA_DB_DC_ELM = starType1_is_DA or starType1=="DC" or starType1=="DB" or starType1=="ELM"
def lnlike(theta, arguments):
    input_files, share_rv, reference_wl, cut_Ha_all, normaliseHa_all, normalised_wavelength, normalised_flux, normalised_err,  inp_resolution, used_RV_boundaries, HJD_values, sigma_clip, the_unique_wavelengths, spec1wl, spec1flux, index_files, dict_cut_wl_min_max = arguments
    if type(input_files)==np.str_:
        input_files, share_rv, reference_wl, cut_Ha_all, normaliseHa_all, normalised_wavelength, normalised_flux, normalised_err,  inp_resolution, used_RV_boundaries, HJD_values, sigma_clip = [input_files], [share_rv], [reference_wl], [cut_Ha_all], [normaliseHa_all], [normalised_wavelength], [normalised_flux], [normalised_err],  [inp_resolution], [used_RV_boundaries], [HJD_values], [sigma_clip]
    
        
    
    if IDX_T1>=0: T1 = theta[IDX_T1]
    if IDX_logg1>=0: logg1 = theta[IDX_logg1]
    if IDX_HoverHe1>=0: HoverHe1 = theta[IDX_HoverHe1]
    if use_forced_orbit:
        if IDX_K1>=0: mcmc_K1 = theta[IDX_K1]
        if IDX_Vg1>=0: mcmc_Vgamma1 = theta[IDX_Vg1]
    if IDX_Scaling>=0: Scaling = theta[IDX_Scaling]
        
    
    
    if want_extraBB:
        mcmc_BBT = theta[param_index["BBT"]] if "BBT" in param_index else None
        mcmc_BBR = theta[param_index["BBR"]] if "BBR" in param_index else None
        bb1 = models.BlackBody(temperature=mcmc_BBT*u.K)
        BBwlgrid=nplinspace(theminww, themaxww, 50000)
        spectrumBB = bb1(BBwlgrid * u.AA)  #power / [area × solid angle × frequency].
        spectrumBB *= np_pi  * u.sr * (mcmc_BBR*696340000)**2
        if fit_phot_SED:
            if IDX_Parallax>=0: mcmc_parallax = theta[IDX_Parallax]
            spectrumBB /= (1000/mcmc_parallax*3.086e+16)**2     #  power / frequency
        
        spectrumBB_Jy = spectrumBB.to("Jy", u.spectral_density(wav=BBwlgrid*u.AA)).value
        spectrumBB_Jy *= ext.extinguish(BBwlgrid*u.AA, Ebv=reddening_Ebv)
        
        spectrumBB = spectrumBB.to("erg/(s cm2 Hz)", u.spectral_density(wav=BBwlgrid*u.AA)).value
        spectrumBB *= ext.extinguish(BBwlgrid*u.AA, Ebv=reddening_Ebv)
        constraintsBB=[BBwlgrid, spectrumBB_Jy]
    else: spectrumBB=0#; constraintsBB=0
    
    
    
    if not isinstance(spec1flux, np.ndarray)   or   arg1_is_photometry_only:   #type(spec1flux).__module__ == np.__name__
        if starType1_is_DA:
            #if not pier_or_antoine=="pier3Dphot_antoine1Dspec":
            Grav1_N, wl_all1_N, flux1_N, Teff1_N = return_DAgrids(T1, logg1)
            #else:
            #    Grav1_N, wl_all1_N, flux1_N, Teff1_N, photGrav1_N, photwl_all1_N, photflux1_N, photTeff1_N = return_DAgrids(T1, logg1)
            #    if len(wl_all1_N)==0:   raise ValueError(len(wl_all1_N), len(Grav1_N), len(flux1_N), len(Teff1_N), T1, logg1)
            
        elif starType1=="DBA" or starType1.startswith("sd"):
            Grav1_N, wl_all1_N, flux1_N, Teff1_N, HoverHe1_N = return_DBAgrids(T1, logg1, HoverHe1)
        elif starType1=="DB":
            Grav1_N, wl_all1_N, flux1_N, Teff1_N = return_DBgrids(T1, logg1)
        elif starType1=="DC":
            Grav1_N, wl_all1_N, flux1_N, Teff1_N = return_DCgrids(T1, logg1)
        elif starType1=="ELM":
            Grav1_N, wl_all1_N, flux1_N, Teff1_N = return_ELMgrids(T1, logg1)
        
    if not arg1_is_photometry_only:
        if not use_forced_orbit:
            if not last_label_has_RV: 
                RV=theta[num_start_RVs:num_end_RVs];  Scaling=theta[-1]
            else:                     RV=theta[num_start_RVs:]
        else:
            if forced_Scaling==False: Scaling=theta[-1]
    
    
    
    if fit_phot_SED:
        if not want_extraBB: constraintsBB=0
        if IDX_Parallax>=0: mcmc_parallax = theta[IDX_Parallax]
        else: mcmc_parallax=0
        
        if ignore_absolute_flux_phot: R1=0 
        elif starType1=="ELM":
            R1 = get_MTR(T1, logg=logg1, return_R_from_T_logg=True, loaded_Istrate=loaded_Istrate, loaded_CO=loaded_CO, loaded_Althaus=loaded_Althaus, force_CO_MTR=force_CO_MTR, ELM=True)
        elif forced_Scaling=="WD" and starType1_is_DA:
            R1 = get_MTR(T1, logg=logg1, return_R_from_T_logg=True, loaded_Istrate=loaded_Istrate, loaded_CO=loaded_CO, loaded_Althaus=loaded_Althaus, force_CO_MTR=force_CO_MTR)
        elif forced_Scaling=="WD" and starType1=="DBA" or starType1=="DB" or starType1=="DC":
            R1 = get_MTR_DB(T1, logg=logg1)
        elif isinstance(forced_Scaling, float): Scaling=forced_Scaling;  R1=0
        
        if IDX_R>=0: R1 = mcmc_R
        if np.isnan(R1): raise ValueError(T1, logg1)
        
        
        
        if star1_DA_DB_DC_ELM:
            H_over_He_values_star1, HoverHe1_value = None, None
        elif starType1=="DBA" or starType1.startswith("sd"):
            H_over_He_values_star1, HoverHe1_value = HoverHe1_N, HoverHe1
        
        smeared_wl, smeared_flux = Fit_phot.fit_phot_SED_single(Grav1_N, wl_all1_N, flux1_N, Teff1_N, H_over_He_values_star1, T1, logg1, HoverHe1_value, min_wl=theminww, max_wl=themaxww, starType1=starType1, R1=R1, parallax=mcmc_parallax, red=reddening_Ebv, extraflux=constraintsBB, ignore_absolute_flux_phot=ignore_absolute_flux_phot, extinction_law = ext)
        
        
        
        if ignore_absolute_flux_phot:
            rchisq_phot, chisq_phot, norm_ignore_abs_flux = Fit_phot.process_photometry_in_each_pb(smeared_wl, smeared_flux, sedfilter, sed_wl, sedflux, sedfluxe, filter_dict=filter_dict, theminww_plot=theminww+50, themaxww_plot=themaxww+50, single_or_double="single", return_points_for_phot_model=False, ignore_absolute_flux_phot=ignore_absolute_flux_phot, need_air_to_vac_conversion=need_air_to_vac)
        else:
            rchisq_phot, chisq_phot = Fit_phot.process_photometry_in_each_pb(smeared_wl, smeared_flux, sedfilter, sed_wl, sedflux, sedfluxe, filter_dict=filter_dict, theminww_plot=theminww+50, themaxww_plot=themaxww+50, single_or_double="single", return_points_for_phot_model=False, ignore_absolute_flux_phot=ignore_absolute_flux_phot, need_air_to_vac_conversion=need_air_to_vac)
        
        if chisq_phot > -1E-7:
            plt.plot(smeared_wl, smeared_flux);  plt.title(str(T1) + "  "+ str(logg1));  plt.show()
            raise ValueError(chisq_phot)
    
    
    if not arg1_is_photometry_only:
        chisq_spec=0
        
        if fit_phot_SED:
            no_need_to_recompute = npamin(smeared_wl) < npamin(the_unique_wavelengths)+npamin(cut_Ha_all.T) - 10 and npamax(smeared_wl) > npamax(the_unique_wavelengths)+npamax(cut_Ha_all.T) + 10
        elif isinstance(spec1flux, np.ndarray): no_need_to_recompute=True   #type(spec1flux).__module__ == np.__name__
        else:   no_need_to_recompute = False
        
        
        
        
        for ref_wl in the_unique_wavelengths:
            mask_ref_wl = reference_wl==ref_wl
            
            #ref_wl_cut_lims_min, ref_wl_cut_lims_max = cut_Ha_all[mask_ref_wl].T
            #cut_wl_min, cut_wl_max = npamin(ref_wl_cut_lims_min), npamax(ref_wl_cut_lims_max)
            
            cut_wl_min, cut_wl_max = dict_cut_wl_min_max[ref_wl]
            
            
            if no_need_to_recompute:
                if fit_phot_SED:
                    mask =  (smeared_wl>ref_wl+cut_wl_min-10) & (smeared_wl<ref_wl+cut_wl_max+10)
                    model_wl1, model_spectrum_star1 = smeared_wl[mask], smeared_flux[mask]
                elif isinstance(spec1flux, np.ndarray):  #type(spec1flux).__module__ == np.__name__:
                    mask1 =  (spec1wl>ref_wl+cut_wl_min-10) & (spec1wl<ref_wl+cut_wl_max+10)
                    model_wl1, model_spectrum_star1 = spec1wl[mask1], spec1flux[mask1]
                
                
                model_wl1, model_spectrum_star1 = make_grid_finer(model_wl1, ref_wl, model_spectrum_star1)

            
            else:
                if star1_DA_DB_DC_ELM:  model_wl1, model_spectrum_star1 = return_model_spectrum_Billinear(wl_all1_N, ref_wl, cut_wl_min, cut_wl_max, Grav1_N, flux1_N, Teff1_N, T1, logg1)
                elif starType1=="DBA": model_wl1, model_spectrum_star1 = return_model_spectrum_DBA(wl_all1_N, ref_wl, cut_wl_min, cut_wl_max, Grav1_N, flux1_N, Teff1_N, HoverHe1_N, T1, logg1, HoverHe1)
                elif starType1.startswith("sd"): model_wl1, model_spectrum_star1 = return_model_spectrum_subdwarf(wl_all1_N, ref_wl, cut_wl_min, cut_wl_max, Grav1_N, flux1_N, Teff1_N, HoverHe1_N, T1, logg1, HoverHe1)
                
                if want_extraBB:
                    model_spectrum_star1 += interp(model_wl1, BBwlgrid, spectrumBB)
                
            
            
            convolved_for_this_ref_wl = {}
            ref_wl_over_speed_of_light = ref_wl/speed_of_light
            # go through all files one by one and do the same as above, but recalculating the interpolated spectrum, which makes things slower
            for (ii, _, sh_rv, modha, cut_lim, norm_lim, aHJD, sigclipspec) in zip(index_files[mask_ref_wl], input_files[mask_ref_wl], share_rv[mask_ref_wl], modelHa[mask_ref_wl], cut_Ha_all[mask_ref_wl], normaliseHa_all[mask_ref_wl], HJD_values[mask_ref_wl], sigma_clip[mask_ref_wl]):  # the mcmc RVs are gone through 1 by one, uses the ii counter.
                modelHa_min, modelHa_max = modha
                cut_limits_min, cut_limits_max = cut_lim
                norm_limits_min, norm_limits_max = norm_lim
                
                
                
                if not use_forced_orbit:
                    mcmc_rv1 = RV[ii] if sh_rv == -1   else  RV[sh_rv]
                else:
                    phi = ((aHJD - forced_T0)%forced_P0)/forced_P0
                    if forced_K1=="Fit":
                        if forced_Vgamma1=="Fit":    mcmc_rv1 = mcmc_Vgamma1 + mcmc_K1*np_sin(2*np_pi*phi)
                        else:    mcmc_rv1 = forced_Vgamma1 + mcmc_K1*np_sin(2*np_pi*phi)
                    else:                   
                        if forced_Vgamma1=="Fit":    mcmc_rv1 = mcmc_Vgamma1 + forced_K1*np_sin(2*np_pi*phi)
                        else: mcmc_rv1 = forced_Vgamma1 + forced_K1*np_sin(2*np_pi*phi)
                    if forced_K1!="Fit" and forced_Vgamma1=="Fit":     mcmc_rv1 = mcmc_Vgamma1 + forced_K1*np_sin(2*np_pi*phi)
                        
                
                
                
                # Smear to the desired resolution
                res = resolutions[ii]
                if (ref_wl, res) not in convolved_for_this_ref_wl:
                    key = (ref_wl, res, model_wl1[10], model_wl1[9])
                    #if key not in KERNEL_CACHE:
                    #    KERNEL_CACHE[key] = Gaussian1DKernel(stddev=(ref_wl/resolutions[ii])/(model_wl1[10]-model_wl1[9])  /  2.3548)
                
                    #interparmodel_old = convolve(model_spectrum_star1, KERNEL_CACHE[key], boundary = 'extend')
                
                    if key not in KERNEL_CACHE:
                        kern_array = Gaussian1DKernel(stddev=(ref_wl/res)/(model_wl1[10]-model_wl1[9])  /  2.3548).array
                        KERNEL_CACHE[key] =  kern_array/kern_array.sum() # need to normalise to preserve flux. astropy does this automatically 
                    
                    convolved_for_this_ref_wl[(ref_wl, res)] = correlate1d(model_spectrum_star1, KERNEL_CACHE[key], mode="nearest")
                
                
                interparmodel = convolved_for_this_ref_wl[(ref_wl, res)]
                
                #if False:
                #    plt.close();   fig, (ax,ax2) = plt.subplots(2)
                #    ax.plot(model_wl1, model_spectrum_star1, c='k');  ax.plot(model_wl1, interparmodel, c='r');   ax.plot(model_wl1, interparmodel_old, c='b');   ax2.plot(model_wl1, 100*(interparmodel-interparmodel_old)/interparmodel, c='k');   plt.show()
                
                
                
                normalised_wavelength = list_norm_wl_grids[ii];    #normalised_flux = list_normalised_flux[ii];    normalised_err = list_normalised_err[ii]
                
                
                
                dlam1 = ref_wl_over_speed_of_light*mcmc_rv1

                if high_RV_amp: modelHa_min+=dlam1; modelHa_max+=dlam1; cut_limits_min+=dlam1; cut_limits_max+=dlam1; norm_limits_min+=dlam1; norm_limits_max+=dlam1
                
                interparr = interp(normalised_wavelength, model_wl1+dlam1, interparmodel)
                
                
                
                #mask = ((normalised_wavelength>ref_wl+cut_limits_min) & (normalised_wavelength<ref_wl+norm_limits_min)) | ((normalised_wavelength>ref_wl+norm_limits_max)   & (normalised_wavelength<ref_wl+cut_limits_max))
                
                #try:
                #    m,c = linear_fit(normalised_wavelength[mask], interparr[mask])
                #    interparr /= (m*normalised_wavelength + c)
                #except: return minus_npinf
                
                i0, i1, i2 = np.searchsorted(normalised_wavelength, [ref_wl + cut_limits_min, ref_wl + norm_limits_min, ref_wl + norm_limits_max], side="left")
                # adjust last bound to be right-inclusive
                i3 = np.searchsorted(normalised_wavelength, ref_wl + cut_limits_max, side="right")
                    
                #try:
                m,c = linear_fit(np.concatenate((normalised_wavelength[i0:i1], normalised_wavelength[i2:i3])), np.concatenate((interparr[i0:i1], interparr[i2:i3])))
                ## apply the normalisation below after slicing and before sigma clipping
                #except: return minus_npinf
                
                
                i0 = np.searchsorted(normalised_wavelength, ref_wl+modelHa_min, side="left")
                i1 = np.searchsorted(normalised_wavelength, ref_wl+modelHa_max, side="right")
                    
                normalised_wavelength_slice, normalised_flux_slice, normalised_err_slice, interparr_slice = normalised_wavelength[i0:i1],  list_normalised_flux[ii][i0:i1],   list_normalised_err[ii][i0:i1],   interparr[i0:i1]
                
                interparr_slice /= (m*normalised_wavelength_slice + c)
                    
                if sigclipspec!=-1:
                    resid = normalised_flux_slice - interparr_slice
                    resid_in_sig = resid/np.std(np.abs(resid))
                    #plt.scatter(normalised_wavelength[desired_range], resid_in_sig);   plt.show()
                        
                    clip_mask = (np.abs(resid_in_sig)>sigclipspec) & (np.abs(normalised_wavelength_slice - ref_wl) > 5)
                    #plt.axhline(0, c='k');   plt.axhline(-1*sigclipspec, c='grey', ls='--');  plt.axhline(sigclipspec, c='grey', ls='--');  plt.scatter(normalised_wavelength[desired_range][clip_mask], resid_in_sig[clip_mask],c='r');  plt.show();  plt.clf()
                    
                    chisq_spec += chisq_block(normalised_flux_slice[~clip_mask], interparr_slice[~clip_mask], normalised_err_slice[~clip_mask])
                    
                    
                else: chisq_spec += chisq_block(normalised_flux_slice, interparr_slice, normalised_err_slice)
                    
                
                    
        #try: rchisq_spec=chisq_spec/(len(share_rv[share_rv==-1]) - 1)
        #except: rchisq_spec=chisq_spec  #  when 1 spectrum is used, enters here
    
    
    if not fit_phot_SED:
        if np.isnan(chisq_spec):    return minus_npinf
        else:   return chisq_spec
    elif fit_phot_SED and not arg1_is_photometry_only:
        #if np.isnan(chisq_spec): plt.plot(normalised_wavelength, interparr1); plt.plot(normalised_wavelength, interparr2); plt.title(str(T1) + "  "+ str(logg1)+"  "+ str(T2)+"  "+ str(logg2));  plt.show()
        if np.isnan(chisq_spec) or np.isnan(chisq_phot):    return minus_npinf
        else:  print(chisq_spec,chisq_phot);  return chisq_spec + chisq_phot
    elif arg1_is_photometry_only:
        return chisq_phot
    else:
        raise ValueError
        
        


def lnprob(theta, arguments):
    lp = lnprior(theta, arguments)
    if lp == minus_npinf:  return minus_npinf
    return lp + lnlike(theta, arguments)





#Test that next step falls within boundaries allowed by the priors
def lnprior_gauss_lorentz(theta, arguments):
    input_files, share_rv, reference_wl, cut_Ha_all, normaliseHa_all, normalised_wavelength, normalised_flux, normalised_err,  inp_resolution, used_RV_boundaries, HJD_values, sigma_clip, the_unique_wavelengths, spec1wl, spec1flux, inputScaling = arguments
    if "K1" in p0labels:            args = npargwhere(p0labels=="K1")[0][0];          mcmc_K1 = theta[args]
    if "Vg1" in p0labels:           args = npargwhere(p0labels=="Vg1")[0][0];         mcmc_Vgamma1 = theta[args]
    
    args = npargwhere(p0labels=="A1_1")[0][0];   gaussLorentz1_A1 = theta[args]
    args = npargwhere(p0labels=="A1_2")[0][0];   gaussLorentz1_A2 = theta[args]
    args = npargwhere(p0labels=="sig1_1")[0][0];   gaussLorentz1_sigma1 = theta[args]
    args = npargwhere(p0labels=="sig1_2")[0][0];   gaussLorentz1_sigma2 = theta[args]
    
    
    if not (A1_1_boundaries[0] < gaussLorentz1_A1 < A1_1_boundaries[1]):
        return minus_npinf
    if not (A1_2_boundaries[0] < gaussLorentz1_A2 < A1_2_boundaries[1]):
        return minus_npinf
    if not (sigma1_1_boundaries[0] < gaussLorentz1_sigma1 < sigma1_1_boundaries[1]):
        return minus_npinf
    if not (sigma1_2_boundaries[0] < gaussLorentz1_sigma2 < sigma1_2_boundaries[1]):
        return minus_npinf
    
    
    
    if not (isinstance(forced_P0, float) and isinstance(forced_T0, float)):
        RV=theta[num_start_RVs:]
        
        
        
    passed = True
    
    if passed==False:  return minus_npinf
    
    
    used_RV_boundaries=np.asarray(used_RV_boundaries)
    if not (isinstance(forced_P0, float) and isinstance(forced_T0, float)):
        #for anRV, anRVbound in zip(RV,used_RV_boundaries):  # go through all individual RVs and make sure they are in boundaries
        #    if not anRVbound[0] < anRV < anRVbound[1]:        return minus_npinf
        if np.any((RV < used_RV_boundaries[:,0]) | (RV > used_RV_boundaries[:,1])):
            return minus_npinf
    else:
        if forced_K1=="Fit":
            if forced_Vgamma1=="Fit":
                if not (p0K1[0] < mcmc_K1 < p0K1[1] and p0Vgamma1[0] < mcmc_Vgamma1 < p0Vgamma1[1]):    return minus_npinf
            else:
                if not p0K1[0] < mcmc_K1 < p0K1[1]:       return minus_npinf
        
        if forced_K1!="Fit" and forced_Vgamma1=="Fit":
            if not p0Vgamma1[0] < mcmc_Vgamma1 < p0Vgamma1[1]:    return minus_npinf
    
    return 0.0
    


if not (starType1.startswith("D")  or starType1.startswith("sd") or starType1=="ELM"):
    @njit
    def gauss_2x_mcmc(x, a1, sigma1, a2, sigma2):#  no offset 'b' because I fit offset the observations to best match the profile anyway. Ignoring b1 b2 also means that b1=b2=0.  No need to include a mean here
        return a1*np.exp(-0.5 * np_square(x/sigma1))   +   a2*np.exp(-0.5 * np_square(x/sigma2))

    @njit
    def lorentz_2x_mcmc(x, a1, sigma1, a2, sigma2):#  no offset 'b' because I fit offset the observations to best match the profile anyway. Ignoring b1 b2 also means that b1=b2=0.  No need to include a mean here
        return (a1/np_pi)  *  (sigma1/(np_square(x) + np_square(sigma1)))  +  (a2/np_pi)  *  (sigma2/(np_square(x) + np_square(sigma2)))

    @njit
    def gauss_lorentz_mcmc(x, a1, sigma1, a2, sigma2):#  no offset 'b' because I fit offset the observations to best match the profile anyway. Ignoring b1 b2 also means that b1=b2=0.  No need to include a mean here
        return a1*np.exp(-0.5 * np_square(x/sigma1))  +  (a2/np_pi)  *  (sigma2/(np_square(x) + np_square(sigma2)))
        




    def lnlike_gauss_lorentz(theta, arguments):
        input_files, share_rv, reference_wl, cut_Ha_all, normaliseHa_all, normalised_wavelength, normalised_flux, normalised_err,  inp_resolution, used_RV_boundaries, HJD_values, sigma_clip, the_unique_wavelengths, spec1wl, spec1flux, inputScaling = arguments
        if type(input_files)==np.str_:
            input_files, share_rv, reference_wl, cut_Ha_all, normaliseHa_all, normalised_wavelength, normalised_flux, normalised_err,  inp_resolution, used_RV_boundaries, HJD_values, sigma_clip = [input_files], [share_rv], [reference_wl], [cut_Ha_all], [normaliseHa_all], [normalised_wavelength], [normalised_flux], [normalised_err],  [inp_resolution], [used_RV_boundaries], [HJD_values], [sigma_clip]
        
        args = npargwhere(p0labels=="A1_1")[0][0];   gaussLorentz1_A1 = theta[args]
        args = npargwhere(p0labels=="A1_2")[0][0];   gaussLorentz1_A2 = theta[args]
        args = npargwhere(p0labels=="sig1_1")[0][0];   gaussLorentz1_sigma1 = theta[args]
        args = npargwhere(p0labels=="sig1_2")[0][0];   gaussLorentz1_sigma2 = theta[args]
        

        
        if "K1" in p0labels:            args = npargwhere(p0labels=="K1")[0][0];          mcmc_K1 = theta[args]
        else:                           mcmc_K1 = forced_K1
        
        if "Vg1" in p0labels:           args = npargwhere(p0labels=="Vg1")[0][0];         mcmc_Vgamma1 = theta[args]
        else:                           mcmc_Vgamma1 = forced_Vgamma1
        
        
        

        
        if not (isinstance(forced_P0, float) and isinstance(forced_T0, float)):
            RV=theta[num_start_RVs:]
        
        
        
        
        chisq_spec=0
        
        index = np.arange(0,len(input_files),1)
        
        the_unique_wavelengths=[npamax(the_unique_wavelengths)]
        for ref_wl in the_unique_wavelengths:
            mask_ref_wl = reference_wl==ref_wl
            ref_wl_cut_lims_min, ref_wl_cut_lims_max = cut_Ha_all[mask_ref_wl].T
            cut_wl_min, cut_wl_max = npamin(ref_wl_cut_lims_min), npamax(ref_wl_cut_lims_max)
            model_wl1 = nplinspace(cut_wl_min, cut_wl_max, int(cut_wl_max-cut_wl_min)*10)
            if starType1=="GG":     model_spectrum_star1 = gauss_2x_mcmc(model_wl1, gaussLorentz1_A1, gaussLorentz1_sigma1, gaussLorentz1_A2, gaussLorentz1_sigma2)
            elif starType1=="LL":   model_spectrum_star1 = lorentz_2x_mcmc(model_wl1, gaussLorentz1_A1, gaussLorentz1_sigma1, gaussLorentz1_A2, gaussLorentz1_sigma2)
            elif starType1=="GL":   model_spectrum_star1 = gauss_lorentz_mcmc(model_wl1, gaussLorentz1_A1, gaussLorentz1_sigma1, gaussLorentz1_A2, gaussLorentz1_sigma2)
            
            model_wl1 = model_wl1 + ref_wl
            
            #plt.plot(model_wl1, model_spectrum_star1,c='k');   plt.plot(model_wl2, model_spectrum_star2,c='r');   plt.show()
            
            
            
            
            # go through all files one by one and do the same as above, but recalculating the interpolated spectrum, which makes things slower
            for (ii, in_fi, sh_rv, modha, cut_lim, norm_lim, aHJD, sigclipspec) in zip(index[mask_ref_wl], input_files[mask_ref_wl], share_rv[mask_ref_wl], modelHa[mask_ref_wl], cut_Ha_all[mask_ref_wl], normaliseHa_all[mask_ref_wl], HJD_values[mask_ref_wl], sigma_clip[mask_ref_wl]):  # the mcmc RVs are gone through 1 by one, uses the ii counter.
                modelHa_min, modelHa_max = modha
                cut_limits_min, cut_limits_max = cut_lim
                norm_limits_min, norm_limits_max = norm_lim
                
                
                
                
                if not (isinstance(forced_P0, float) and isinstance(forced_T0, float)):
                    if sh_rv == -1:  mcmc_rv1 = RV[ii]
                    else:            mcmc_rv1 = RV[sh_rv]
                else:
                    phi = ((aHJD - forced_T0)%forced_P0)/forced_P0
                    if forced_K1=="Fit":     
                        if forced_Vgamma1=="Fit":    mcmc_rv1 = mcmc_Vgamma1 + mcmc_K1*np_sin(2*np_pi*phi)
                        else:    mcmc_rv1 = forced_Vgamma1 + mcmc_K1*np_sin(2*np_pi*phi)
                    else:                   
                        if forced_Vgamma1=="Fit":    mcmc_rv1 = mcmc_Vgamma1 + forced_K1*np_sin(2*np_pi*phi)
                        else: mcmc_rv1 = forced_Vgamma1 + forced_K1*np_sin(2*np_pi*phi)
                    if forced_K1!="Fit" and forced_Vgamma1=="Fit":     mcmc_rv1 = mcmc_Vgamma1 + forced_K1*np_sin(2*np_pi*phi)
                        
                
                
                
                normalised_wavelength = list_norm_wl_grids[ii];    normalised_flux = list_normalised_flux[ii];    normalised_err = list_normalised_err[ii];    inp_resolution = resolutions[ii]
                
                
                dlam1 = ref_wl*mcmc_rv1/speed_of_light
                if high_RV_amp: modelHa_min+=dlam1; modelHa_max+=dlam1; cut_limits_min+=dlam1; cut_limits_max+=dlam1; norm_limits_min+=dlam1; norm_limits_max+=dlam1
                
                
                # interpolate the model onto the observation's wavelength grid
                interparr = interp(model_wl1, model_wl1+dlam1, model_spectrum_star1)   +   1
                
                
                # Smear to the resolution desired
                
                
                #interparr = convolve(interparr, Gaussian1DKernel(stddev=resstd), boundary = 'extend')
                kern_array = Gaussian1DKernel((ref_wl/inp_resolution)/(model_wl1[10]-model_wl1[9])  /  2.3548).array
                interparr = correlate1d(interparr, kern_array/kern_array.sum(), mode="nearest")
                
                
                interparr = interp(normalised_wavelength, model_wl1, interparr)
                    
                #plt.plot(normalised_wavelength, normalised_flux);   plt.plot(normalised_wavelength, interparr);   plt.show()
                
                
                #mask = ((normalised_wavelength>ref_wl+cut_limits_min) & (normalised_wavelength<ref_wl+norm_limits_min)) | ((normalised_wavelength>ref_wl+norm_limits_max)   & (normalised_wavelength<ref_wl+cut_limits_max))
                
                
                #try:
                #    m,c = linear_fit(normalised_wavelength[mask], interparr[mask])
                #    interparr /= (m*normalised_wavelength + c)
                #except: return minus_npinf
                
                i0, i1, i2 = np.searchsorted(normalised_wavelength, [ref_wl + cut_limits_min, ref_wl + norm_limits_min, ref_wl + norm_limits_max], side="left")
                # adjust last bound to be right-inclusive
                i3 = np.searchsorted(normalised_wavelength, ref_wl + cut_limits_max, side="right")
                    
                #try:
                m,c = linear_fit(np.concatenate((normalised_wavelength[i0:i1], normalised_wavelength[i2:i3])), np.concatenate((interparr[i0:i1], interparr[i2:i3])))
                ## apply the normalisation below after slicing and before sigma clipping
                #except: return minus_npinf
                
                interparr /= (m*normalised_wavelength + c)
                
                
                if False:
                    mask_rv=True
                    lam_rv_remove = ref_wl*50/speed_of_light
                    if mask_rv:   aaamask = (normalised_wavelength > ref_wl + dlam2 + lam_rv_remove) | (normalised_wavelength < ref_wl + dlam2 - lam_rv_remove)
                    else:         aaamask = normalised_wavelength==normalised_wavelength
                else:   aaamask = ~np.isnan(normalised_wavelength)
                
                
                
                desired_range = (normalised_wavelength>ref_wl+modelHa_min)  &  (normalised_wavelength<ref_wl+modelHa_max) & aaamask
                if sigclipspec!=-1:
                    resid = normalised_flux-interparr
                    resid_in_sig = resid/np.std(np.abs(resid[desired_range]))
                    
                    clip_mask = (np.abs(resid_in_sig[desired_range])>sigclipspec) & (np.abs(normalised_wavelength[desired_range] - ref_wl) > 5)
                else: clip_mask=np.isnan(normalised_flux[desired_range]) # clip_mask=normalised_flux[desired_range]!=normalised_flux[desired_range]
                
                
                
                #off = polyfit(normalised_wavelength[desired_range][~clip_mask], normalised_flux[desired_range][~clip_mask] - interparr[desired_range][~clip_mask], w=1/normalised_err[desired_range][~clip_mask], deg=0)[0]
                w_=1/np_square(normalised_err[desired_range][~clip_mask])
                off = np.sum(w_ * (normalised_flux[desired_range][~clip_mask] - interparr[desired_range][~clip_mask])) / np.sum(w_)
                

                ## Now on to calculating chisq
                chisq_mask = desired_range & aaamask
                chisq_spec += -0.5*np.sum((np_square(normalised_flux[chisq_mask][~clip_mask]-(off+interparr[chisq_mask][~clip_mask])))/np_square(normalised_err[chisq_mask][~clip_mask]))
                
                
        
        
        if np.isnan(chisq_spec):    return minus_npinf
        else:   return chisq_spec
            


    #Test that next step falls within boundaries allowed by the priors
    def lnprior_quad_lorentz(theta, arguments):
        input_files, share_rv, reference_wl, cut_Ha_all, normaliseHa_all, normalised_wavelength, normalised_flux, normalised_err,  inp_resolution, used_RV_boundaries, HJD_values, sigma_clip, the_unique_wavelengths, spec1wl, spec1flux, spec2wl, spec2flux, inputScaling = arguments
        if "K1" in p0labels:            args = npargwhere(p0labels=="K1")[0][0];          mcmc_K1 = theta[args]
        if "Vg1" in p0labels:           args = npargwhere(p0labels=="Vg1")[0][0];         mcmc_Vgamma1 = theta[args]
        
        args = npargwhere(p0labels=="A1_1")[0][0];   gaussLorentz1_A1 = theta[args]
        args = npargwhere(p0labels=="sig1_1")[0][0];   gaussLorentz1_sigma1 = theta[args]
        
        
        if not (A1_1_boundaries[0] < gaussLorentz1_A1 < A1_1_boundaries[1]):
            return minus_npinf
        if not (sigma1_1_boundaries[0] < gaussLorentz1_sigma1 < sigma1_1_boundaries[1]):
            return minus_npinf
        
        
        
        if not (isinstance(forced_P0, float) and isinstance(forced_T0, float)):
            RV=theta[num_start_RVs:]
            
            
        #used_RV_boundaries=np.asarray(used_RV_boundaries)
        if not (isinstance(forced_P0, float) and isinstance(forced_T0, float)):
            #for anRV, anRVbound in zip(RV,used_RV_boundaries):  # go through all individual RVs and make sure they are in boundaries
            #    if not anRVbound[0] < anRV < anRVbound[1]:        return minus_npinf
            if np.any((RV < used_RV_boundaries[:,0]) | (RV > used_RV_boundaries[:,1])):
                return minus_npinf
        else:
            if forced_K1=="Fit":
                if forced_Vgamma1=="Fit":
                    if not (p0K1[0] < mcmc_K1 < p0K1[1] and p0Vgamma1[0] < mcmc_Vgamma1 < p0Vgamma1[1]):    return minus_npinf
                else:
                    if not p0K1[0] < mcmc_K1 < p0K1[1]:       return minus_npinf
            
            if forced_K1!="Fit" and forced_Vgamma1=="Fit":
                if not p0Vgamma1[0] < mcmc_Vgamma1 < p0Vgamma1[1]:    return minus_npinf
        
        return 0.0


    def lnlike_quad_lorentz(theta, arguments):
        input_files, share_rv, reference_wl, cut_Ha_all, normaliseHa_all, normalised_wavelength, normalised_flux, normalised_err,  inp_resolution, used_RV_boundaries, HJD_values, sigma_clip, the_unique_wavelengths, spec1wl, spec1flux, spec2wl, spec2flux, inputScaling = arguments
        if type(input_files)==np.str_:
            input_files, share_rv, reference_wl, cut_Ha_all, normaliseHa_all, normalised_wavelength, normalised_flux, normalised_err,  inp_resolution, used_RV_boundaries, HJD_values, sigma_clip = [input_files], [share_rv], [reference_wl], [cut_Ha_all], [normaliseHa_all], [normalised_wavelength], [normalised_flux], [normalised_err],  [inp_resolution], [used_RV_boundaries], [HJD_values], [sigma_clip]
        
        args = npargwhere(p0labels=="A1_1")[0][0];   gaussLorentz1_A1 = theta[args]
        args = npargwhere(p0labels=="sig1_1")[0][0];   gaussLorentz1_sigma1 = theta[args]

        
        if "K1" in p0labels:            args = npargwhere(p0labels=="K1")[0][0];          mcmc_K1 = theta[args]
        else:                           mcmc_K1 = forced_K1
        
        if "Vg1" in p0labels:           args = npargwhere(p0labels=="Vg1")[0][0];         mcmc_Vgamma1 = theta[args]
        else:                           mcmc_Vgamma1 = forced_Vgamma1
        
        

        
        if not (isinstance(forced_P0, float) and isinstance(forced_T0, float)):
            RV=theta[num_start_RVs:]
        
        
        
        chisq_spec=0
        
        index = np.arange(0,len(input_files),1)
        
        the_unique_wavelengths=[npamax(the_unique_wavelengths)]
        for ref_wl in the_unique_wavelengths:
            mask_ref_wl = reference_wl==ref_wl
            ref_wl_cut_lims_min, ref_wl_cut_lims_max = cut_Ha_all[mask_ref_wl].T
            cut_wl_min, cut_wl_max = npamin(ref_wl_cut_lims_min), npamax(ref_wl_cut_lims_max)
            model_wl1 = nplinspace(cut_wl_min, cut_wl_max, int(cut_wl_max-cut_wl_min)*10)
            
            
            model_spectrum_star1 = lorentz_2x_mcmc(model_wl1, gaussLorentz1_A1, gaussLorentz1_sigma1, 0, 1)
            
            
            model_wl1 = model_wl1 + ref_wl
            
            
            
            
            # go through all files one by one and do the same as above, but recalculating the interpolated spectrum, which makes things slower
            for (ii, in_fi, sh_rv, modha, cut_lim, norm_lim, aHJD, sigclipspec) in zip(index[mask_ref_wl], input_files[mask_ref_wl], share_rv[mask_ref_wl], modelHa[mask_ref_wl], cut_Ha_all[mask_ref_wl], normaliseHa_all[mask_ref_wl], HJD_values[mask_ref_wl], sigma_clip[mask_ref_wl]):  # the mcmc RVs are gone through 1 by one, uses the ii counter.
                modelHa_min, modelHa_max = modha
                cut_limits_min, cut_limits_max = cut_lim
                norm_limits_min, norm_limits_max = norm_lim
                
                
                
                if not (isinstance(forced_P0, float) and isinstance(forced_T0, float)):
                    if sh_rv == -1:  mcmc_rv1 = RV[ii]
                    else:            mcmc_rv1 = RV[sh_rv]
                else:
                    phi = ((aHJD - forced_T0)%forced_P0)/forced_P0
                    if forced_K1=="Fit":     
                        if forced_Vgamma1=="Fit":    mcmc_rv1 = mcmc_Vgamma1 + mcmc_K1*np_sin(2*np_pi*phi)
                        else:    mcmc_rv1 = forced_Vgamma1 + mcmc_K1*np_sin(2*np_pi*phi)
                    else:                   
                        if forced_Vgamma1=="Fit":    mcmc_rv1 = mcmc_Vgamma1 + forced_K1*np_sin(2*np_pi*phi)
                        else: mcmc_rv1 = forced_Vgamma1 + forced_K1*np_sin(2*np_pi*phi)
                    if forced_K1!="Fit" and forced_Vgamma1=="Fit":     mcmc_rv1 = mcmc_Vgamma1 + forced_K1*np_sin(2*np_pi*phi)
                        
                
                
                
                normalised_wavelength = list_norm_wl_grids[ii];    normalised_flux = list_normalised_flux[ii];    normalised_err = list_normalised_err[ii];    inp_resolution = resolutions[ii]
                
                
                dlam1 = ref_wl*mcmc_rv1/speed_of_light
                if high_RV_amp: modelHa_min+=dlam1; modelHa_max+=dlam1; cut_limits_min+=dlam1; cut_limits_max+=dlam1; norm_limits_min+=dlam1; norm_limits_max+=dlam1

                
                
                # interpolate the model onto the observation's wavelength grid
                interparr = interp(model_wl1, model_wl1+dlam1, model_spectrum_star1)   +   1
                
                
                # Smear to the resolution desired
                #interparr = convolve(interparr, Gaussian1DKernel(stddev=resstd), boundary = 'extend')
                kern_array = Gaussian1DKernel((ref_wl/inp_resolution)/(model_wl1[10]-model_wl1[9])  /  2.3548).array
                interparr = correlate1d(interparr, kern_array/kern_array.sum(), mode="nearest")
                interparr = interp(normalised_wavelength, model_wl1, interparr)
                    
                
                m4, m3, m2, m1, c = polyfit(normalised_wavelength, normalised_flux - interparr, 4)
                quad = m4 * normalised_wavelength**4 + m3 * normalised_wavelength**3 + m2 * np_square(normalised_wavelength)  +  m1*normalised_wavelength  +  c
                # plt.plot(normalised_wavelength, normalised_flux);  plt.plot(normalised_wavelength, quad,c='k');  plt.plot(normalised_wavelength, quad + interparr,c='r');  plt.plot(normalised_wavelength, interparr,c='g');  plt.show()    
                interparr += quad
                
                
                #mask = ((normalised_wavelength>ref_wl+cut_limits_min) & (normalised_wavelength<ref_wl+norm_limits_min)) | ((normalised_wavelength>ref_wl+norm_limits_max)   & (normalised_wavelength<ref_wl+cut_limits_max))
                
                
                #try:
                #    m,c = linear_fit(normalised_wavelength[mask], interparr[mask])
                #    interparr /= (m*normalised_wavelength + c)
                #except: return minus_npinf
                
                i0, i1, i2 = np.searchsorted(normalised_wavelength, [ref_wl + cut_limits_min, ref_wl + norm_limits_min, ref_wl + norm_limits_max], side="left")
                # adjust last bound to be right-inclusive
                i3 = np.searchsorted(normalised_wavelength, ref_wl + cut_limits_max, side="right")
                    
                #try:
                m,c = linear_fit(np.concatenate((normalised_wavelength[i0:i1], normalised_wavelength[i2:i3])), np.concatenate((interparr[i0:i1], interparr[i2:i3])))
                ## apply the normalisation below after slicing and before sigma clipping
                #except: return minus_npinf
                
                interparr /= (m*normalised_wavelength + c)
                
                
                
                
                aaamask = normalised_wavelength==normalised_wavelength
                
                
                
                desired_range = (normalised_wavelength>ref_wl+modelHa_min)  &  (normalised_wavelength<ref_wl+modelHa_max) & aaamask
                if sigclipspec!=-1:
                    resid = normalised_flux - interparr
                    resid_in_sig = resid/np.std(np.abs(resid[desired_range]))
                    
                    clip_mask = (np.abs(resid_in_sig[desired_range])>sigclipspec)   & (np.abs(normalised_wavelength[desired_range] - ref_wl) > 5)
                else: clip_mask=np.isnan(normalised_flux[desired_range]) #clip_mask=normalised_flux[desired_range]!=normalised_flux[desired_range]
                
                
                
                #off = polyfit(normalised_wavelength[desired_range][~clip_mask], normalised_flux[desired_range][~clip_mask] - interparr[desired_range][~clip_mask], w=1/normalised_err[desired_range][~clip_mask], deg=0)[0]
                w_=1/np_square(normalised_err[desired_range][~clip_mask])
                off = np.sum(w_ * (normalised_flux[desired_range][~clip_mask] - interparr[desired_range][~clip_mask])) / np.sum(w_)

                ## Now on to calculating chisq
                chisq_mask = desired_range & aaamask
                chisq_spec += -0.5*np.sum((np_square(normalised_flux[chisq_mask][~clip_mask]-(off+interparr[chisq_mask][~clip_mask])))/np_square(normalised_err[chisq_mask][~clip_mask]))
                
                
        
        
        if np.isnan(chisq_spec):    return minus_npinf
        else:   return chisq_spec



    def lnprob_gauss_lorentz(theta, arguments):
        lp = lnprior_gauss_lorentz(theta, arguments)
        if not np.isfinite(lp):
            return minus_npinf
        return lp + lnlike_gauss_lorentz(theta, arguments)



    def lnprob_quad_lorentz(theta, arguments):
        lp = lnprior_quad_lorentz(theta, arguments)
        if not np.isfinite(lp):
            return minus_npinf
        return lp + lnlike_quad_lorentz(theta, arguments)











if sys_arg1=="RV" or sys_arg1=="RV_gauss":
    desired_wl=6562.81
    # load in atmospheric result
    found_out_scaling=False
    with open("out/result.out") as resultfile:
        result_lines = resultfile.readlines()
        for iii, lll in enumerate(result_lines):
            if starType1.startswith("D") or starType1.startswith("sd") or starType1=="ELM":
                if "Teff1:" in lll:
                    T1_med=float(result_lines[iii+1].split("\t")[0])
                elif "Logg1:" in lll:
                    logg1_med=float(result_lines[iii+1].split("\t")[0])
                elif "H/He1:" in lll:
                    HoverHe1_med=float(result_lines[iii+1].split("\t")[0])
                elif "Scaling:" in lll:
                    Scaling_med=float(result_lines[iii+1].split("\t")[0])
                    found_out_scaling=True
            else:
                if "A1_1:" in lll:
                    A1_1_med=float(result_lines[iii+1].split("\t")[0])
                elif "sig1_1:" in lll:
                    sig1_1_med=float(result_lines[iii+1].split("\t")[0])
                    
        resultfile.close()
    
    
    if starType1.startswith("D") or starType1.startswith("sd") or starType1=="ELM":
        try: T1_med
        except: T1_med = forced_teff1
        try: logg1_med
        except: logg1_med = forced_logg1
        
        if found_out_scaling==False and fit_phot_SED:
            if forced_Scaling==False:    Scaling_med = Scaling_med
            elif starType1=="ELM":
                R1 = get_MTR(T1_med, logg=logg1_med, return_R_from_T_logg=True, loaded_Istrate=loaded_Istrate, loaded_CO=loaded_CO, loaded_Althaus=loaded_Althaus, force_CO_MTR=force_CO_MTR, ELM=True)
            elif forced_Scaling=="WD" and starType1_is_DA:
                R1 = get_MTR(T1_med, logg=logg1_med, return_R_from_T_logg=True, loaded_Istrate=loaded_Istrate, loaded_CO=loaded_CO, loaded_Althaus=loaded_Althaus, force_CO_MTR=force_CO_MTR)
            elif forced_Scaling=="WD" and starType1=="DBA" or starType1=="DB" or starType1=="DC":
                R1 = get_MTR_DB(T1_med, logg=logg1_med)
            else: Scaling_med=forced_Scaling
    
    
        pier_or_antoine="mixed"#"pier3Dphot_antoine1Dspec"
        for tempcnt, (temperature_star, logg_star, starType) in enumerate(zip([T1_med],[logg1_med], [starType1])):
            minval=10000;   maxval=-10000
            if starType=="DA":
                if not pier_or_antoine=="pier3Dphot_antoine1Dspec":
                    if tempcnt==0:     Grav1_N, wl_all1_N, flux1_N, Teff1_N = return_DAgrids(temperature_star, logg_star)
                else:
                    if tempcnt==0:     Grav1_N, wl_all1_N, flux1_N, Teff1_N, photGrav1_N, photwl_all1_N, photflux1_N, photTeff1_N = return_DAgrids(temperature_star, logg_star)
                

            elif starType=="DBA" or starType.startswith("sd"):
                if tempcnt==0:    HoverHestar=HoverHe1_med;    Grav1_N, wl_all1_N, flux1_N, Teff1_N, HoverHe1_N = return_DBAgrids(temperature_star, logg_star, HoverHestar)
            
            
            elif starType=="DB":
                if tempcnt==0:    Grav1_N, wl_all1_N, flux1_N, Teff1_N = return_DBgrids(temperature_star, logg_star)
            
            elif starType=="DC":
                if tempcnt==0:    Grav1_N, wl_all1_N, flux1_N, Teff1_N = return_DCgrids(temperature_star, logg_star)
            
            elif starType=="ELM":
                if tempcnt==0:   Grav1_N, wl_all1_N, flux1_N, Teff1_N = return_ELMgrids(temperature_star, logg_star)
        
    else:   Scaling_med=1

    
    
    cut_limits_min, cut_limits_max = npamin(cut_Ha_all.T), npamax(cut_Ha_all.T)
    
    if starType1.startswith("D")  or starType1.startswith("sd") or starType1=="ELM":
        if star1_DA_DB_DC_ELM: model_wl1, model_spectrum_star1 = return_model_spectrum_Billinear(wl_all1_N, desired_wl, cut_limits_min-20, cut_limits_max+20, Grav1_N, flux1_N, Teff1_N, T1_med, logg1_med)
        elif starType1=="DBA": model_wl1, model_spectrum_star1 = return_model_spectrum_DBA(wl_all1_N, desired_wl, cut_limits_min-20, cut_limits_max+20, Grav1_N, flux1_N, Teff1_N, HoverHe1_N, T1_med, logg1_med, HoverHe1_med)
        elif starType1.startswith("sd"):  model_wl1, model_spectrum_star1 = return_model_spectrum_subdwarf(wl_all1_N, desired_wl, cut_limits_min-20, cut_limits_max+20, Grav1_N, flux1_N, Teff1_N, HoverHe1_N, T1_med, logg1_med, HoverHe1_med)
    
    else:
        model_wl1 = nplinspace(cut_limits_min, cut_limits_max, int(cut_limits_max-cut_limits_min)*10) #+ ref_wl
        if starType1=="GG":     model_spectrum_star1 = gauss_2x_mcmc(model_wl1, A1_1_med, sig1_1_med, A1_2_med, sig1_2_med) + 1
        elif starType1=="LL":   model_spectrum_star1 = lorentz_2x_mcmc(model_wl1, A1_1_med, sig1_1_med, A1_2_med, sig1_2_med) + 1
        elif starType1=="GL":   model_spectrum_star1 = gauss_lorentz_mcmc(model_wl1, A1_1_med, sig1_1_med, A1_2_med, sig1_2_med) + 1
        if starType1=="quadLorentz":
            model_spectrum_star1 = lorentz_2x_mcmc(model_wl1, A1_1_med, sig1_1_med, 0, 1)
        model_wl1 = model_wl1 + npamax(reference_wl)
            
    
    
    from scipy.optimize import least_squares
    
    
    if sys_arg1=="RV_gauss":
        desired_refwl = npamax(reference_wl)
        mask_ref_wl = reference_wl==desired_refwl
        
        
        ###################################
        ##### ADD EXTRA GAUSSIAN IF DESIRED
        ###################################
        try: file_ignore = np.asarray([config_info["file_ignore"]])[0]
        except: file_ignore = []
        
        
        
        
        
        ndim=2
        p0A1 = [-0.1, 0]
        p0std_dev1 = [0, 1]
        
        pos_min = np.array([p0A1[0], p0std_dev1[0]])
        pos_max = np.array([p0A1[1], p0std_dev1[1]])
        p0range = np.array([p0A1, p0std_dev1])
        p0labels = np.array(["A1", "std1"])
        for ii, in_fi in enumerate(input_files[mask_ref_wl]):
            if not in_fi in file_ignore:
                rvbound1 = RV_boundaries1[ii]
                
                ndim+=1
                pos_min = np.append(pos_min, rvbound1[0]);   pos_max = np.append(pos_max, rvbound1[1])
                p0range = np.concatenate((p0range, np.array([rvbound1])))
                p0labels = np.append(p0labels,"RV1_"+str(ii))
                
        
        nwalkers=len(p0labels)+(len(p0labels)-2)*2 + 2
        burnin=50
        nsteps=50
        
        def lnprior_gauss(theta, arguments):
            A1, std_dev1 = theta[0], theta[1]
            RVs = theta[2:]
            RVs_star1 = RVs
            
            
            if p0A1[0]<A1<p0A1[1] and p0std_dev1[0]<std_dev1<p0std_dev1[1]:
                return 0.0
            else:   return np_inf
        
        def agauss(x, A, cen, std_dev):
            return A*np.exp(-np_square(x-cen)/(2*std_dev**2))

        def lnlike_gauss(theta, arguments):
            A1, std_dev1 = theta[0], theta[1]
            RVs = theta[2:]
            RVs_star1 = RVs
            
            input_files, reference_wl, cut_Ha_all, normaliseHa_all, list_norm_wl_grids, list_normalised_flux, list_normalised_err,  resolutions, used_RV_boundaries, wl1, spec1, desired_refwl = arguments
            
            
            gauss1 = agauss(wl1-desired_refwl, A1, 0, std_dev1)
            
            mask_ref_wl = reference_wl==desired_refwl
            chisq=0
            for ii, (in_fi, modha, cut_lim, norm_lim, RV1) in enumerate(zip(input_files[mask_ref_wl], modelHa[mask_ref_wl], cut_Ha_all[mask_ref_wl], normaliseHa_all[mask_ref_wl], RVs_star1)):
                if not in_fi in file_ignore:
                    wl_RV1 = RV1/speed_of_light * desired_refwl
                    normalised_wavelength, normalised_flux, normalised_err, inp_resolution = list_norm_wl_grids[ii], list_normalised_flux[ii], list_normalised_err[ii], resolutions[ii]
                    rvbound1 = RV_boundaries1[ii]
                    modelHa_min, modelHa_max = modha
                    cut_limits_min, cut_limits_max = cut_lim
                    norm_limits_min, norm_limits_max = norm_lim
                    
                    
                    resAA = desired_refwl/inp_resolution
                    
                    
                    #smear_model_spectrum_star1 = convolve(spec1, Gaussian1DKernel(stddev=resAA/(wl1[10]-wl1[9])  /  2.3548), boundary = 'extend')
                    kern_array = Gaussian1DKernel(stddev=resAA/(wl1[10]-wl1[9])  /  2.3548).array
                    smear_model_spectrum_star1 = correlate1d(spec1, kern_array/kern_array.sum(), mode="nearest")
                    
                    smear_model_spectrum_star1 = interp(wl1, wl1+wl_RV1, smear_model_spectrum_star1)
                    
                    
                    interparr = smear_model_spectrum_star1
                    
                    
                    mask = ((wl1>desired_refwl+cut_limits_min) & (wl1<desired_refwl+norm_limits_min)) | ((wl1>desired_refwl+norm_limits_max)   & (wl1<desired_refwl+cut_limits_max))
                    
                    #m,c =  polyfit(wl1[mask], interparr[mask], deg=1)
                    m,c = linear_fit(wl1[mask], interparr[mask])
                    interparr /= (m*wl1 + c)
                    interparr = interp(normalised_wavelength, wl1, interparr)
                    
                    
                    #smear_gauss1 = convolve(gauss1, Gaussian1DKernel(stddev=resAA/(wl1[10]-wl1[9])  /  2.3548), boundary = 'extend')
                    kern_array = Gaussian1DKernel(stddev=resAA/(wl1[10]-wl1[9])  /  2.3548).array
                    smear_gauss1 = correlate1d(gauss1, kern_array/kern_array.sum(), mode="nearest")
                    
                    smear_gauss1 = interp(normalised_wavelength, wl1+wl_RV1, smear_gauss1)
                    
                    
                    #plt.plot(normalised_wavelength, interparr+smear_gauss1+smear_gauss2,c='g')
                    #plt.plot(normalised_wavelength, interparr,c='r');  plt.plot(normalised_wavelength, normalised_flux, c='k')
                    ##plt.plot(normalised_wavelength, smear_gauss1+1, c='orange');   plt.plot(normalised_wavelength, smear_gauss2+1, c='b')
                    ##plt.plot(normalised_wavelength, smear_gauss1+smear_gauss2+1, c='purple')
                    #plt.title(str(A1) + "   " + str(A2) + "   " + str(std_dev1) + "   " + str(std_dev2));   plt.show()
                    
                    
                    desired_range = (normalised_wavelength>desired_wl-40)  &  (normalised_wavelength<desired_wl+40)
                    chisq += -0.5*np.sum((np_square(normalised_flux[desired_range]-interparr[desired_range]))/np_square(normalised_err[desired_range]))
                    
                    
            return chisq
            
        
        
        def lnprob_gauss(theta, arguments):
            lp = lnprior_gauss(theta, arguments)
            if not np.isfinite(lp):
                return minus_npinf
            return lp + lnlike_gauss(theta, arguments)
        
                    
        
                
        pool = MPIPool()
        if not pool.is_master():
            pool.wait()
            sys.exit(0)
        print("Starting MCMC")
        


        psize = pos_max - pos_min
        p0 = [pos_min + psize*np.random.rand(ndim) for i in range(nwalkers)]
        
        
        
        sampler = EnsembleSampler(nwalkers, ndim, lnprob_gauss, pool=pool, args=[[input_files, reference_wl, cut_Ha_all, normaliseHa_all, list_norm_wl_grids, list_normalised_flux, list_normalised_err,  resolutions, used_RV_boundaries, model_wl1, model_spectrum_star1, desired_refwl]])
        pos, prob, state = sampler.run_mcmc(p0,burnin,progress=True)
        samples = sampler.flatchain
        print("Finished burn-in")



        #Make a corner plot which shows values
        sampler.reset()

        pos, prob, state = sampler.run_mcmc(pos,nsteps,progress=True)
        print("MCMC completed")
        pool.close()

        samples = sampler.flatchain
        np.savetxt("RVfits/Gauss_MCMC_samples.dat",samples)

        #Make a corner plot which shows values
        samples=nploadtxt("RVfits/Gauss_MCMC_samples.dat")
        #raise ValueError(len(p0range), len(samples))
        print(samples)
        
        A1_result = samples[::,0];    std_dev1_result = samples[::,1]
        A1_med = np.percentile(A1_result, 50, axis=0);  A1_min = np.percentile(A1_result, 16, axis=0);   A1_max = np.percentile(A1_result, 84, axis=0)
        std_dev1_med = np.percentile(std_dev1_result, 50, axis=0);  std_dev1_min = np.percentile(std_dev1_result, 16, axis=0);   std_dev1_max = np.percentile(std_dev1_result, 84, axis=0)
        
        
        #if plot_corner==True:
        #    fig2 = corner(samples, labels=p0labels, range=p0range, bins=30,smooth=True, quantiles=[0.16, 0.5, 0.84], show_titles=True, labels_args={"fontsize": 40}, title_fmt = '.3f')
        #    fig2.savefig("RVfits/Gauss_corner.pdf")
        #    del fig2
        #plt.close()
        
        
        
        
        
        
        
        
        
        
    ############################
    ##### RUN RVS FOR A SOLUTION
    ############################

    def WDmodel(x, RV1, wl1, spec1, gauss1=np.array([1,1])):
        wl_RV1 = RV1/speed_of_light * desired_refwl
        
        
        # interpolate the model onto the observation's wavelength grid
        interparr = interp(x, wl1+wl_RV1, spec1)
        
        
        mask = ((x>desired_refwl+cut_limits_min) & (x<desired_refwl+norm_limits_min)) | ((x>desired_refwl+norm_limits_max)   & (x<desired_refwl+cut_limits_max))
        
        #m,c =  polyfit(x[mask], interparr[mask], deg=1)
        m,c = linear_fit(x[mask], interparr[mask])
        interparr /= (m*x + c)
        
        
        if gauss1[0]!=1:
            interparr += interp(x,wl1+wl_RV1,gauss1)
        
        return interparr

    
    def calc_model(params, x, wl1, spec1,gauss1):
        '''Uses a cosine to model the pulsations'''
        RV1, extra_norm, coff = params
        #plt.scatter(x, (WDmodel(x, RV1, RV2, wl1, spec1, wl2, spec2,gauss1,gauss2) + offset)/(x*extra_norm + coff));  plt.title(str(extra_norm) + "  " + str(coff));  plt.show()
        return (WDmodel(x, RV1, wl1, spec1,gauss1))/(x*extra_norm + coff)


    def residual(params, xxx, yyy, yyyerr,wl1,spec1,gauss1):
        '''Calculates residuals for a given model'''
        model = calc_model(params, xxx, wl1, spec1,gauss1)
        return (yyy-model) / yyyerr


    def fit_bootstrap(params, xxx, yyy, yyyerr, bounds, num_its, wl1, spec1, gauss1=np.array([1,1])):
        '''Samples the data a thousand times, fits each sample using least-squares,
        then reports median and standard deviation of the result'''
        RV1_guess, extra_norm_guess, coff_guess = params
        RV1, extra_norm, coff = [], [], []
        data = np.array((xxx, yyy, yyyerr)).T
        for i in range(num_its):
            # Select 100% of our sample
            sample = data[np.random.choice(len(data),size=int(1.0*len(data)), replace=True)]
            # get the vectors back
            x = sample.T[0]
            y = sample.T[1]
            err = sample.T[2]
            lsm_fit = least_squares(residual, [RV1_guess, extra_norm_guess, coff_guess], method='trf',
                                args=(x,y,err,wl1,spec1,gauss1), ftol=1E-10, bounds=((bounds[0], bounds[2], bounds[4]), (bounds[1], bounds[3], bounds[5])))
            
            
            RV1.append(lsm_fit.x[0])
            extra_norm.append(lsm_fit.x[1])
            coff.append(lsm_fit.x[2])
        
        return np.median(RV1), np.std(RV1), np.median(extra_norm), np.std(extra_norm), np.median(coff), np.std(coff)
    
    
    
    def calc_model2(params, x, wl1, spec1,gauss1):
        '''Uses a cosine to model the pulsations'''
        RV1, offset = params
        #plt.scatter(x, WDmodel(x, RV1, RV2, wl1, spec1, wl2, spec2,gauss1,gauss2) + offset);  plt.show()
        return WDmodel(x, RV1, wl1, spec1, gauss1) + offset


    def residual2(params, xxx, yyy, yyyerr,wl1,spec1,gauss1):
        '''Calculates residuals for a given model'''
        model = calc_model2(params, xxx, wl1, spec1, gauss1)

        mask_narrow = (xxx > desired_refwl-40) & (xxx < desired_refwl+40)
        
        return (yyy[mask_narrow]-model[mask_narrow]) / yyyerr[mask_narrow]


    def fit_bootstrap2(params, xxx, yyy, yyyerr, bounds, num_its, wl1, spec1, gauss1=np.array([1,1])):
        '''Samples the data a thousand times, fits each sample using least-squares,
        then reports median and standard deviation of the result'''
        RV1_guess, off_guess = params
        RV1, offset = [], []
        data = np.array((xxx, yyy, yyyerr)).T
        for i in range(num_its):
            sample = data[np.random.choice(len(data),size=int(1.0*len(data)), replace=True)]
            x = sample.T[0];    y = sample.T[1];    err = sample.T[2]
            lsm_fit = least_squares(residual2, [RV1_guess, off_guess], method='trf',
                                args=(x,y,err,wl1,spec1,gauss1), ftol=1E-10, bounds=((bounds[0], bounds[2]), (bounds[1], bounds[3])))
            
            
            RV1.append(lsm_fit.x[0]);    offset.append(lsm_fit.x[1])
        
        
        return np.median(RV1), np.std(RV1), np.median(offset), np.std(offset)
    
    
    




    try: os.mkdir("RVfits")
    except: None
    
    
    rvfilename=[]
    desired_refwl = npamax(reference_wl)
    mask_ref_wl = reference_wl==desired_refwl
    for ii, (in_fi, modha, cut_lim, norm_lim, aHJD, sigclipspec) in enumerate(zip(input_files[mask_ref_wl], modelHa[mask_ref_wl], cut_Ha_all[mask_ref_wl], normaliseHa_all[mask_ref_wl], HJD_values[mask_ref_wl], sigma_clip[mask_ref_wl])):
        try:
            normalised_wavelength, normalised_flux, normalised_err, inp_resolution = list_norm_wl_grids[ii], list_normalised_flux[ii], list_normalised_err[ii], resolutions[ii]
            rvbound1 = RV_boundaries1[ii]
            modelHa_min, modelHa_max = modha
            cut_limits_min, cut_limits_max = cut_lim
            norm_limits_min, norm_limits_max = norm_lim
            
            
            resAA = desired_refwl/inp_resolution
            
            
            #smear_model_spectrum_star1 = convolve(model_spectrum_star1, Gaussian1DKernel(stddev=0.5*resAA/(model_wl1[10]-model_wl1[9])), boundary = 'extend')
            kern_array = Gaussian1DKernel(stddev=resAA/(model_wl1[10]-model_wl1[9])  /  2.3548).array
            smear_model_spectrum_star1 = correlate1d(model_spectrum_star1, kern_array/kern_array.sum(), mode="nearest")
            
            if sys_arg1=="RV_gauss":
                gauss1 = agauss(model_wl1, A1_med, desired_wl, std_dev1_med)
                
                #smear_gauss1 = convolve(gauss1, Gaussian1DKernel(stddev=resAA/(model_wl1[10]-model_wl1[9])  /  2.3548), boundary = 'extend')
                kern_array = Gaussian1DKernel(stddev=resAA/(wl1[10]-wl1[9])  /  2.3548).array
                smear_gauss1 = correlate1d(gauss1, kern_array/kern_array.sum(), mode="nearest")
            
            if starType1=="quadLorentz":
                smear_model_spectrum_star1_temp = smear_model_spectrum_star1 + 1 - 1
                m4, m3, m2, m1, c = polyfit((normalised_wavelength-ref_wl), normalised_flux - interp(normalised_wavelength, model_wl1, smear_model_spectrum_star1), 4)
                quad = m4 * (model_wl1-ref_wl)**4  +  m3 * (model_wl1-ref_wl)**3  +  m2 * np_square(model_wl1-ref_wl)  +  m1*(model_wl1-ref_wl)  +  c
                smear_model_spectrum_star1= smear_model_spectrum_star1_temp + quad
                
                combined_spectrum_dummy = smear_model_spectrum_star1
                mask_negative_grad=np.array([])
                first_up, first_down, second_up, second_down = True, False, False, False
                for cnt, val in enumerate(combined_spectrum_dummy):
                    try:
                        if first_up==True:
                            if combined_spectrum_dummy[cnt+1] - combined_spectrum_dummy[cnt] > 0:
                                mask_negative_grad = np.append(mask_negative_grad, True)
                            else:
                                mask_negative_grad = np.append(mask_negative_grad, False)
                                first_up=False
                        elif first_down==True:
                            mask_negative_grad = np.append(mask_negative_grad, False)
                            if combined_spectrum_dummy[cnt+1] - combined_spectrum_dummy[cnt] > 0:
                                first_down=False; second_up=True
                        elif second_up==True:
                            mask_negative_grad = np.append(mask_negative_grad, False)
                            if combined_spectrum_dummy[cnt+1] - combined_spectrum_dummy[cnt] < 0:
                                second_down=True; second_up=False
                        elif second_down==True:
                            mask_negative_grad = np.append(mask_negative_grad, True)
                        else:
                            mask_negative_grad = np.append(mask_negative_grad, False)
                            if combined_spectrum_dummy[cnt+1] - combined_spectrum_dummy[cnt] > 0:
                                first_down=True;   first_up=False
                    except:   mask_negative_grad = np.append(mask_negative_grad, True)
                
                mask_negative_grad=mask_negative_grad.astype(bool)
                
                while len(smear_model_spectrum_star1) != len(mask_negative_grad): # this is bad. I don't know why sometimes they aren't the same length. ehhhh
                    if len(smear_model_spectrum_star1) < len(mask_negative_grad):
                        mask_negative_grad=mask_negative_grad[:-1]
                    elif len(smear_model_spectrum_star1) > len(mask_negative_grad):
                        mask_negative_grad=mask_negative_grad[1:]
                
                smear_model_spectrum_star1[mask_negative_grad] = npamax(smear_model_spectrum_star1[~mask_negative_grad])
                
                #plt.plot(model_wl1[~mask_negative_grad], smear_model_spectrum_star1[~mask_negative_grad], c='k');   plt.show()
            
            
            Low_SNR=True  # note that this improvement to normalisation only makes a noticeable difference when the SNR is low (because the normalisation of the data is not good). For speed, it can absolutely be ignored, but if you're analysing a small sample or on a case by case basis I recommend to leave it on. I noticed an accuracy of a couple 100ms-1 improved in SNR=25 in the wings for Halpha fits and a big improvement in precision for SNR=10-15 data.
            RV1 = npmean(rvbound1)   # this is the initial guess for the bootstrap
            if Low_SNR:
                # First try to improve the accuracy of the normalisation using the model and the full wavelength range supplied
                RV1 = npmean(rvbound1)   # this is the initial guess for the bootstrap
                if sys_arg1=="RV_gauss":
                    RV1, RV1err, extra_norm, extra_norm_err, coff, coff_err = fit_bootstrap([RV1, 0, 1],  normalised_wavelength,  normalised_flux,  normalised_err, bounds=[rvbound1[0], rvbound1[1], -0.02,0.02, -20, 20], num_its=25, wl1=model_wl1, spec1=smear_model_spectrum_star1, gauss1=smear_gauss1)
                else:
                    RV1, RV1err, extra_norm, extra_norm_err, coff, coff_err = fit_bootstrap([RV1, 0, 1],  normalised_wavelength,  normalised_flux,  normalised_err, bounds=[rvbound1[0], rvbound1[1], -0.02,0.02, -20, 20], num_its=25, wl1=model_wl1, spec1=smear_model_spectrum_star1)
                
                # clip out the bad points
                if sigclipspec!=-1:
                    resid = normalised_flux - (WDmodel(normalised_wavelength, RV1, wl1=model_wl1, spec1=smear_model_spectrum_star1))/(normalised_wavelength*extra_norm + coff)
                    resid_in_sig = resid/np.std(np.abs(resid))
                    clip_mask = (np.abs(resid_in_sig)<sigclipspec)  | ((normalised_wavelength < desired_refwl+5) & (normalised_wavelength > desired_refwl-5))
                else: clip_mask=~np.isnan(normalised_flux) # clip_mask=normalised_flux==normalised_flux
                
                
                # Try to improve the accuracy of the normalisation again with the full wavelength range, this time with the bad points sigma clipped
                if sys_arg1=="RV_gauss":
                    RV1, RV1err, extra_norm, extra_norm_err, coff, coff_err = fit_bootstrap([RV1, extra_norm, coff],  normalised_wavelength[clip_mask],  normalised_flux[clip_mask],  normalised_err[clip_mask], bounds=[rvbound1[0], rvbound1[1], -0.02,0.02, -20, 20], num_its=100, wl1=model_wl1, spec1=smear_model_spectrum_star1, gauss1=smear_gauss1)
                else:
                    RV1, RV1err, extra_norm, extra_norm_err, coff, coff_err = fit_bootstrap([RV1, extra_norm, coff],  normalised_wavelength[clip_mask],  normalised_flux[clip_mask],  normalised_err[clip_mask], bounds=[rvbound1[0], rvbound1[1], -0.02,0.02, -20, 20], num_its=100, wl1=model_wl1, spec1=smear_model_spectrum_star1) 
                
                
                # Apply the tweaked normalisation to the data
                #plt.plot(normalised_wavelength, normalised_flux, c='k')
                normalised_flux*=(normalised_wavelength*extra_norm + coff)
                
                mask = ((normalised_wavelength>desired_refwl+cut_limits_min) & (normalised_wavelength<desired_refwl+norm_limits_min)) | ((normalised_wavelength>desired_refwl+norm_limits_max)   & (normalised_wavelength<desired_refwl+cut_limits_max))
                # and lastly make the spectrum normalised to 1 again using the desired region with 1 sigma clipping iteration to the normalisation region
                #m_, c_ = polyfit(normalised_wavelength[mask]-desired_refwl, normalised_flux[mask], deg=1)
                #m_,c_ = linear_fit_weighted(normalised_wavelength[mask]-desired_refwl, normalised_flux[mask], np.ones_like(interparr[mask]))
                m_,c_ = linear_fit(normalised_wavelength[mask]-desired_refwl, normalised_flux[mask])
                resid=normalised_flux[mask] - (normalised_wavelength[mask]*m_ + c)
                try:
                    mask2=np.abs(resid)<2.5
                    #m_, c_ = polyfit(normalised_wavelength[mask][mask2]-desired_refwl, normalised_flux[mask][mask2], deg=1)
                    #m_,c_ = linear_fit_weighted(normalised_wavelength[mask][mask2]-desired_refwl, normalised_flux[mask][mask2], np.full((len(interparr[mask][mask2]),), 1))
                    m_,c_ = linear_fit(normalised_wavelength[mask][mask2]-desired_refwl, normalised_flux[mask][mask2])
                    normalised_flux/=c_
                except: 
                    normalised_flux/=c_
                
                
            
            
            if sigclipspec!=-1  and not starType1=="quadLorentz":
                resid = normalised_flux - (WDmodel(normalised_wavelength, RV1, wl1=model_wl1, spec1=smear_model_spectrum_star1))
                resid_in_sig = resid/np.std(np.abs(resid))
                clip_mask = (np.abs(resid_in_sig)<sigclipspec) | ((normalised_wavelength < desired_refwl+5) & (normalised_wavelength > desired_refwl-5))
            else: clip_mask=~np.isnan(normalised_flux) #clip_mask=normalised_flux==normalised_flux
            
            
            
            mask_narrow = ((normalised_wavelength > desired_refwl-25) & (normalised_wavelength < desired_refwl+25)) | ((normalised_wavelength<desired_refwl+norm_limits_min+5) | (normalised_wavelength>desired_refwl+norm_limits_max-5))
            if sigclipspec!=-1:
                # fit for RV1 RV2 with a narrowed range around the line cores
                RV1, RV1err, off, off_err = fit_bootstrap2([RV1, 0],  normalised_wavelength[clip_mask],  normalised_flux[clip_mask],  normalised_err[clip_mask], bounds=[rvbound1[0], rvbound1[1], -0.2, 0.2], num_its=50, wl1=model_wl1, spec1=smear_model_spectrum_star1)
                
                
                # clip the narrowed area
                mask_narrow = ((normalised_wavelength > desired_refwl-25) & (normalised_wavelength < desired_refwl+25)) | ((normalised_wavelength<desired_refwl+norm_limits_min+5) | (normalised_wavelength>desired_refwl+norm_limits_max-5))
                resid = normalised_flux[mask_narrow] - (WDmodel(normalised_wavelength, RV1, wl1=model_wl1, spec1=smear_model_spectrum_star1) + off)[mask_narrow]
                resid_in_sig = resid/np.std(np.abs(resid))
                clip_mask2 = ((np.abs(resid_in_sig)<sigclipspec) | ((normalised_wavelength[mask_narrow] < desired_refwl+5) & (normalised_wavelength[mask_narrow] > desired_refwl-5))) | ((normalised_wavelength[mask_narrow]>desired_refwl+norm_limits_max-5) | (normalised_wavelength[mask_narrow]<desired_refwl+norm_limits_min+5))
                    
            else: clip_mask2=normalised_flux[mask_narrow]==normalised_flux[mask_narrow]; off=0
            
            
            # fit for RV1 RV2 with a narrowed range around the line cores for a final result
            RV1, RV1err, off, off_err = fit_bootstrap2([RV1, off],  normalised_wavelength[mask_narrow][clip_mask2],  normalised_flux[mask_narrow][clip_mask2],  normalised_err[mask_narrow][clip_mask2], bounds=[rvbound1[0], rvbound1[1], -0.2, 0.2], num_its=200, wl1=model_wl1, spec1=smear_model_spectrum_star1)
            
            
            if True:
                print(in_fi)
                fig, (ax, ax2) = plt.subplots(1,2,gridspec_kw={'width_ratios': [2, 2]})#,sharey=True)
                plt.subplots_adjust(wspace=.0)
                if sys_arg1=="RV_gauss":
                    ax.plot(normalised_wavelength,  normalised_flux,c='k');    ax.plot(normalised_wavelength, WDmodel(normalised_wavelength, RV1, wl1=model_wl1, spec1=smear_model_spectrum_star1, gauss1=smear_gauss1) + off, c='orange'); ax.scatter(normalised_wavelength[~clip_mask],  normalised_flux[~clip_mask],c='pink'); ax.scatter(normalised_wavelength[mask_narrow][~clip_mask2],  normalised_flux[mask_narrow][~clip_mask2],c='r')
                else:
                    ax.plot(normalised_wavelength,  normalised_flux,c='k');    ax.plot(normalised_wavelength, WDmodel(normalised_wavelength, RV1, wl1=model_wl1, spec1=smear_model_spectrum_star1) + off, c='orange'); ax.scatter(normalised_wavelength[~clip_mask],  normalised_flux[~clip_mask],c='pink'); ax.scatter(normalised_wavelength[mask_narrow][~clip_mask2],  normalised_flux[mask_narrow][~clip_mask2],c='r')
                mask_small_region = (normalised_wavelength>desired_refwl-17) & (normalised_wavelength<desired_refwl+17)
                if sys_arg1=="RV_gauss":
                    ax2.plot(speed_of_light*(normalised_wavelength[mask_small_region]-desired_refwl)/desired_refwl,  normalised_flux[mask_small_region],c='k');    ax2.plot(speed_of_light*(normalised_wavelength[mask_small_region]-desired_refwl)/desired_refwl, WDmodel(normalised_wavelength, RV1, wl1=model_wl1, spec1=smear_model_spectrum_star1, gauss1=smear_gauss1)[mask_small_region] + off, c='orange')
                else:
                    ax2.plot(speed_of_light*(normalised_wavelength[mask_small_region]-desired_refwl)/desired_refwl,  normalised_flux[mask_small_region],c='k');    ax2.plot(speed_of_light*(normalised_wavelength[mask_small_region]-desired_refwl)/desired_refwl, WDmodel(normalised_wavelength, RV1, wl1=model_wl1, spec1=smear_model_spectrum_star1)[mask_small_region]  + off, c='orange')
                ax2.set_yticks([])
                ax2.axvline(-100,c='grey', ls='dotted')
                ax2.axvline(100,c='grey', ls='dotted')
                ax.set_title("RV1=" + str(np.round(RV1,1)) + " " + str(np.round(RV1err,1)));  ax2.set_title("R=" + str(inp_resolution) + "  " + str(rvbound1)); plt.savefig("RVfits/"+str(in_fi)+".png", dpi=300) # plt.show()
                plt.close()
                rvfilename.append([in_fi, aHJD, RV1, RV1err])
        except Exception as e: print(e); rvfilename.append([in_fi, aHJD, "ERROR", "ERROR"])
    np.savetxt("RVfits/RVfit_results.dat", rvfilename, fmt="%s", delimiter="\t",header="Observed velocities. For relativistic correction to source velocities (~0.14kms-1 for 200kms-1),  vsource  =  vobs/np.sqrt((1+vobs/c) / (1-vobs/c) )")
    
    
    

elif sys_arg1=="ATM" or arg1_is_photometry_only:
    pool = MPIPool()
    if not pool.is_master():
        pool.wait()
        sys.exit(0)
    print("Starting MCMC")
    if isinstance(forced_teff1, list):   forced_teff1 = forced_teff1[0]
    if isinstance(forced_logg1, list):   forced_logg1 = forced_logg1[0]
    try:
        if isinstance(forced_HoverHe1, list):   forced_HoverHe1 = forced_HoverHe1[0]
    except: None
    
        
    if starType1.startswith("D")  or starType1.startswith("sd") or starType1=="ELM":
        if is_config_info_given:
            dict_cut_wl_min_max = {}
            for ref_wl in npunique(reference_wl):
                mask_ref_wl = reference_wl==ref_wl
                ref_wl_cut_lims_min, ref_wl_cut_lims_max = cut_Ha_all[mask_ref_wl].T
                cut_wl_min, cut_wl_max = npamin(ref_wl_cut_lims_min), npamax(ref_wl_cut_lims_max)
                dict_cut_wl_min_max[ref_wl] = [cut_wl_min, cut_wl_max]
        
        if forced_teff1!=0 and forced_logg1!=0:
            if starType1_is_DA or starType1=="ELM":
                if starType1_is_DA:     Grav1_N, wl_all1_N, flux1_N, Teff1_N = return_DAgrids(forced_teff1, forced_logg1)
                elif starType1=="ELM":  Grav1_N, wl_all1_N, flux1_N, Teff1_N = return_ELMgrids(forced_teff1, forced_logg1)
                model_wl1, model_spectrum_star1 = return_model_spectrum_Billinear(wl_all1_N, 5000, -5000, 5000, Grav1_N, flux1_N, Teff1_N, forced_teff1, forced_logg1)
            elif starType1.startswith("sd"):
                Grav1_N, wl_all1_N, flux1_N, Teff1_N, HoverHe1_N = return_DBAgrids(forced_teff1, forced_logg1, forced_HoverHe1)
                model_wl1, model_spectrum_star1 = return_model_spectrum_subdwarf(wl_all1_N, 5000, -5000, 5000, Grav1_N, flux1_N, Teff1_N, HoverHe1_N, T1_med, logg1_med, HoverHe1_med)
            
            
            sampler = EnsembleSampler(nwalkers, ndim, lnprob, pool=pool, args=[[input_files, share_rv, reference_wl, cut_Ha_all, normaliseHa_all, list_norm_wl_grids, list_normalised_flux, list_normalised_err,  resolutions, np.asarray(used_RV_boundaries), HJD_values, sigma_clip, npunique(reference_wl), model_wl1, model_spectrum_star1, np.arange(0,len(input_files),1), dict_cut_wl_min_max]])
            
            
        else:
            if is_config_info_given:
                sampler = EnsembleSampler(nwalkers, ndim, lnprob, pool=pool, args=[[input_files, share_rv, reference_wl, cut_Ha_all, normaliseHa_all, list_norm_wl_grids, list_normalised_flux, list_normalised_err,  resolutions, np.asarray(used_RV_boundaries), HJD_values, sigma_clip, npunique(reference_wl), None, None, np.arange(0,len(input_files),1), dict_cut_wl_min_max]])
            else:
                sampler = EnsembleSampler(nwalkers, ndim, lnprob, pool=pool, args=[[None, None, None, None, None, list_norm_wl_grids, list_normalised_flux, list_normalised_err,  None, None, None, None, None, None, None, None, None]])
    
    elif starType1=="quadLorentz":
        sampler = EnsembleSampler(nwalkers, ndim, lnprob_quad_lorentz, pool=pool, args=[[input_files, share_rv, reference_wl, cut_Ha_all, normaliseHa_all, list_norm_wl_grids, list_normalised_flux, list_normalised_err,  resolutions, np.asarray(used_RV_boundaries), HJD_values, sigma_clip, npunique(reference_wl), None, None, None, None, None]])
    
    else:
        sampler = EnsembleSampler(nwalkers, ndim, lnprob_gauss_lorentz, pool=pool, args=[[input_files, share_rv, reference_wl, cut_Ha_all, normaliseHa_all, list_norm_wl_grids, list_normalised_flux, list_normalised_err,  resolutions, np.asarray(used_RV_boundaries), HJD_values, sigma_clip, npunique(reference_wl), None, None, None]])
    
    
    
    if nwalkers/ndim<2:   raise ValueError("Your number of walkers is less than twice the size of the number of dimensions. Num dimensions = ", ndim, " nwalkers = ", nwalkers)
    
    pos, prob, state = sampler.run_mcmc(p0,burnin,progress=True)
    samples = sampler.flatchain
    if plot_burnin:
        np.savetxt("out/MCMC_samples_burnin.dat",samples)
    #np.savetxt("out/MCMC_burninpos.dat",pos)
    print("Finished burn-in")



    

    if plot_burnin:
        #Make a corner plot which shows values
        samples=nploadtxt("out/MCMC_samples_burnin.dat")
        fig = corner(samples, labels=p0labels, range=p0range, bins=30,smooth=True, quantiles=[0.16, 0.5, 0.84], show_titles=True, labels_args={"fontsize": 40}, title_fmt = '.3f')
        fig.savefig("out/corner_burnin.pdf");  plt.close();  del fig
    

    sampler.reset()

    pos, prob, state = sampler.run_mcmc(pos,nsteps,progress=True)
    print("MCMC completed")
    pool.close()

    samples = sampler.flatchain
    
    if plot_corner:
        np.savetxt("out/MCMC_samples.dat",samples)
        
        fig2 = corner(samples, labels=p0labels, range=p0range, bins=30,smooth=True, quantiles=[0.16, 0.5, 0.84], show_titles=True, labels_args={"fontsize": 40}, title_fmt = '.3f')
        fig2.savefig("out/corner.pdf")
        plt.close()
        del fig2
    
    
    
    lines_to_write = []
    print(p0labels)
    if starType1.startswith("D") or starType1.startswith("sd") or starType1=="ELM":
        if IDX_T1>=0:
            Teff1_result = samples[::,IDX_T1]
            T1_med = np.percentile(Teff1_result, 50, axis=0);  T1_min = np.percentile(Teff1_result, 16, axis=0);   T1_max = np.percentile(Teff1_result, 84, axis=0)
            lines_to_write.append("Teff1:\n")
            lines_to_write.append(str(T1_med) + "\t" + str(np.percentile(Teff1_result, 16, axis=0) - T1_med) + "\t" + str(np.percentile(Teff1_result, 84, axis=0) - T1_med) + "\n")
        else:   T1_med = forced_teff1;   T1_min = 0;   T1_max=0
            

        if IDX_logg1>=0:
            logg1_result = samples[::,IDX_logg1]
            logg1_med = np.percentile(logg1_result, 50, axis=0);   logg1_min = np.percentile(logg1_result, 16, axis=0);   logg1_max = np.percentile(logg1_result, 84, axis=0)
            lines_to_write.append("Logg1:\n")
            lines_to_write.append(str(logg1_med) + "\t" + str(np.percentile(logg1_result, 16, axis=0) - logg1_med) + "\t" + str(np.percentile(logg1_result, 84, axis=0) - logg1_med) + "\n")
        else:   logg1_med = forced_logg1;   logg1_min = 0;   logg1_max=0


        if IDX_HoverHe1>=0:
            HoverHe1_result = samples[::,IDX_HoverHe1]
            HoverHe1_med = np.percentile(HoverHe1_result, 50, axis=0);   HoverHe1_min = np.percentile(HoverHe1_result, 16, axis=0);   HoverHe1_max = np.percentile(HoverHe1_result, 84, axis=0)
            lines_to_write.append("H/He1:\n")
            lines_to_write.append(str(HoverHe1_med) + "\t" + str(np.percentile(HoverHe1_result, 16, axis=0) - HoverHe1_med) + "\t" + str(np.percentile(HoverHe1_result, 84, axis=0) - HoverHe1_med) + "\n")
        else:   HoverHe1_med = forced_HoverHe1;   HoverHe1_min = 0;   HoverHe1_max=0
    
    else:
        if "A1_1" in p0labels:
            args = npargwhere(p0labels=="A1_1")[0][0];          A1_1_result = samples[::,args]
            A1_1_med = np.percentile(A1_1_result, 50, axis=0);  A1_1_min = np.percentile(A1_1_result, 16, axis=0);   A1_1_max = np.percentile(A1_1_result, 84, axis=0)
            lines_to_write.append("A1_1:\n")
            lines_to_write.append(str(A1_1_med) + "\t" + str(np.percentile(A1_1_result, 16, axis=0) - A1_1_med) + "\t" + str(np.percentile(A1_1_result, 84, axis=0) - A1_1_med) + "\n")
        
        if "sig1_1" in p0labels:
            args = npargwhere(p0labels=="sig1_1")[0][0];          sig1_1_result = samples[::,args]
            sig1_1_med = np.percentile(sig1_1_result, 50, axis=0);  sig1_1_min = np.percentile(sig1_1_result, 16, axis=0);   sig1_1_max = np.percentile(sig1_1_result, 84, axis=0)
            lines_to_write.append("sig1_1:\n")
            lines_to_write.append(str(sig1_1_med) + "\t" + str(np.percentile(sig1_1_result, 16, axis=0) - sig1_1_med) + "\t" + str(np.percentile(sig1_1_result, 84, axis=0) - sig1_1_med) + "\n")
        if "A1_2" in p0labels:
            args = npargwhere(p0labels=="A1_2")[0][0];          A1_2_result = samples[::,args]
            A1_2_med = np.percentile(A1_2_result, 50, axis=0);  A1_2_min = np.percentile(A1_2_result, 16, axis=0);   A1_2_max = np.percentile(A1_2_result, 84, axis=0)
            lines_to_write.append("A1_2:\n")
            lines_to_write.append(str(A1_2_med) + "\t" + str(np.percentile(A1_2_result, 16, axis=0) - A1_2_med) + "\t" + str(np.percentile(A1_2_result, 84, axis=0) - A1_2_med) + "\n")
        if "sig1_2" in p0labels:
            args = npargwhere(p0labels=="sig1_2")[0][0];          sig1_2_result = samples[::,args]
            sig1_2_med = np.percentile(sig1_2_result, 50, axis=0);  sig1_2_min = np.percentile(sig1_2_result, 16, axis=0);   sig1_2_max = np.percentile(sig1_2_result, 84, axis=0)
            lines_to_write.append("sig1_2:\n")
            lines_to_write.append(str(sig1_2_med) + "\t" + str(np.percentile(sig1_2_result, 16, axis=0) - sig1_2_med) + "\t" + str(np.percentile(sig1_2_result, 84, axis=0) - sig1_2_med) + "\n")



    if IDX_K1>=0:
        K1_result = samples[::,IDX_K1]
        K1_med = np.percentile(K1_result, 50, axis=0);     K1_min = np.percentile(K1_result, 16, axis=0);   K1_max = np.percentile(K1_result, 84, axis=0)
        lines_to_write.append("K1:\n")
        lines_to_write.append(str(K1_med) + "\t" + str(np.percentile(K1_result, 16, axis=0) - K1_med) + "\t" + str(np.percentile(K1_result, 84, axis=0) - K1_med) + "\n")
    else:   
        if is_config_info_given: K1_med = forced_K1;   K1_min = 0;   K1_max=0


    if IDX_Vg1>=0:
        Vgamma1_result = samples[::,IDX_Vg1]
        Vgamma1_med = np.percentile(Vgamma1_result, 50, axis=0);   Vgamma1_min = np.percentile(Vgamma1_result, 16, axis=0);   Vgamma1_max = np.percentile(Vgamma1_result, 84, axis=0)
        lines_to_write.append("Vg1:\n")
        lines_to_write.append(str(Vgamma1_med) + "\t" + str(np.percentile(Vgamma1_result, 16, axis=0) - Vgamma1_med) + "\t" + str(np.percentile(Vgamma1_result, 84, axis=0) - Vgamma1_med) + "\n")
    else:   
        if is_config_info_given: Vgamma1_med = forced_Vgamma1;   Vgamma1_min = 0;   Vgamma1_max=0


    if IDX_Scaling>=0:
        Scaling_result = samples[::,IDX_Scaling]
        Scaling_med = np.percentile(Scaling_result, 50, axis=0);   Scaling_min = np.percentile(Scaling_result, 16, axis=0);   Scaling_max = np.percentile(Scaling_result, 84, axis=0)
        lines_to_write.append("Scaling:\n")
        lines_to_write.append(str(Scaling_med) + "\t" + str(np.percentile(Scaling_result, 16, axis=0) - Scaling_med) + "\t" + str(np.percentile(Scaling_result, 84, axis=0) - Scaling_med) + "\n")
    else:   
        if is_config_info_given: Scaling_med = forced_Scaling;   Scaling_min = 0;   Scaling_max=0
    
    if IDX_Parallax>=0:
        parallax_result = samples[::,IDX_Parallax]
        parallax_med = np.percentile(parallax_result, 50, axis=0);   parallax_min = np.percentile(parallax_result, 16, axis=0);   parallax_max = np.percentile(parallax_result, 84, axis=0)
        lines_to_write.append("Parallax:\n")
        lines_to_write.append(str(parallax_med) + "\t" + str(np.percentile(parallax_result, 16, axis=0) - parallax_med) + "\t" + str(np.percentile(parallax_result, 84, axis=0) - parallax_med) + "\n")



    if IDX_R>=0:
        R_result = samples[::,IDX_R]
        R_med = np.percentile(R_result, 50, axis=0);   R_min = np.percentile(R_result, 16, axis=0);   R_max = np.percentile(R_result, 84, axis=0)
        lines_to_write.append("R:\n")
        lines_to_write.append(str(R_med) + "\t" + str(np.percentile(R_result, 16, axis=0) - R_med) + "\t" + str(np.percentile(R_result, 84, axis=0) - R_med) + "\n")
    
    
    
    if IDX_BBT>=0:
        BBT_result = samples[::,IDX_BBT]
        BBT_med = np.percentile(BBT_result, 50, axis=0);   BBT_min = np.percentile(BBT_result, 16, axis=0);   BBT_max = np.percentile(BBT_result, 84, axis=0)
        lines_to_write.append("BBT:\n")
        lines_to_write.append(str(BBT_med) + "\t" + str(np.percentile(BBT_result, 16, axis=0) - BBT_med) + "\t" + str(np.percentile(BBT_result, 84, axis=0) - BBT_med) + "\n")
    
    
    if IDX_BBR>=0:
        BBR_result = samples[::,IDX_BBR]
        BBR_med = np.percentile(BBR_result, 50, axis=0);   BBR_min = np.percentile(BBR_result, 16, axis=0);   BBR_max = np.percentile(BBR_result, 84, axis=0)
        lines_to_write.append("BBR:\n")
        lines_to_write.append(str(BBR_med) + "\t" + str(np.percentile(BBR_result, 16, axis=0) - BBR_med) + "\t" + str(np.percentile(BBR_result, 84, axis=0) - BBR_med) + "\n")
    
    if IDX_T1>=0 and IDX_logg1>=0:
        if starType1=="DA":
            R1 = get_MTR(T1_med, logg=logg1_med, return_R_from_T_logg=True, loaded_Istrate=loaded_Istrate, loaded_CO=loaded_CO, loaded_Althaus=loaded_Althaus)
        elif starType1=="ELM": 
            R1 = get_MTR(T1_med, logg=logg1_med, return_R_from_T_logg=True, loaded_Istrate=loaded_Istrate, loaded_CO=loaded_CO, loaded_Althaus=loaded_Althaus, ELM=True)
        elif starType1=="DBA"  or starType1=="DB" or starType1=="DC":
            R1 = get_MTR_DB(T1_med, logg=logg1_med)
            
        if starType1=="DA" or starType1=="ELM":
            M1 = get_MTR(T1_med, logg=logg1_med, return_M=True, loaded_Istrate=loaded_Istrate, loaded_CO=loaded_CO, loaded_Althaus=loaded_Althaus)
            lines_to_write.append("M1:"+str(M1)+"\n")
        
        lines_to_write.append("R1:"+str(R1)+"\n")
        





    # save just the median for individual epoch pngs with fit and observations
    if fit_phot_SED: # no starType1.startswith("sd") yet
        if forced_Scaling==False:    Scaling_med = Scaling_med
        elif starType1=="ELM":
            R1 = get_MTR(T1_med, logg=logg1_med, return_R_from_T_logg=True, loaded_Istrate=loaded_Istrate, loaded_CO=loaded_CO, loaded_Althaus=loaded_Althaus, force_CO_MTR=force_CO_MTR, ELM=True)
        elif forced_Scaling=="WD" and starType1_is_DA: 
            R1 = get_MTR(T1_med, logg=logg1_med, return_R_from_T_logg=True, loaded_Istrate=loaded_Istrate, loaded_CO=loaded_CO, loaded_Althaus=loaded_Althaus, force_CO_MTR=force_CO_MTR)
        elif forced_Scaling=="WD" and starType1=="DBA" or starType1=="DB" or starType1=="DC":
            R1 = get_MTR_DB(T1_med, logg=logg1_med)
        else: Scaling_med=forced_Scaling



    
    if plot_fancy==True:
        def sample_mass_MC(teff, tefferr, logg, loggerr, n_samples=5000, seed=None):
            """
            Monte Carlo propagation of Teff/logg errors through get_MTR to get
            a representative mass distribution.
            """
            rng = np.random.default_rng(seed)

            teff_samples = rng.normal(teff, tefferr, n_samples)
            logg_samples = rng.normal(logg, loggerr, n_samples)
            
            mask_out_of_bound = (teff_samples>p0T1[0]) & (teff_samples<p0T1[1]) & (logg_samples<p0logg1[1]) & (logg_samples>p0logg1[0])
            print("MASKED TO " + str(p0T1[0]) + "<T<" + str(p0T1[1]) + " and "+str(p0logg1[0]) + "<logg<" + str(p0logg1[1]) + " for mass errors")
            teff_samples = teff_samples[mask_out_of_bound]
            logg_samples = logg_samples[mask_out_of_bound]
            n_samples = len(teff_samples)
            

            masses = np.full(n_samples, np.nan)

            for i in range(n_samples):
                m = np.asarray(get_MTR(
                    teff_samples[i], logg=logg_samples[i], return_M=True,
                    Althaus_or_Istrate="Istrate",
                    loaded_Istrate=[], loaded_CO=[], loaded_Althaus=[]
                ))
                mask = ~np.isnan(m)
                if mask.any():
                    masses[i] = m[mask][0]

            masses = masses[~np.isnan(masses)]  # drop failed evaluations

            if len(masses) == 0:
                raise RuntimeError("All MC samples failed to produce a valid mass.")

            med = np.median(masses)
            lo, hi = np.percentile(masses, [16, 84])  # ~1-sigma equivalent

            return med, hi - med, lo - med
    
    
        medmass1, upper_err, lower_err = sample_mass_MC(
            T1_med, ((T1_med-T1_min) + (T1_max - T1_med))/2, logg1_med, ((logg1_med-logg1_min) + (logg1_max - logg1_med))/2, n_samples=100
        )
        
        lines_to_write.append("Mass:\n")
        lines_to_write.append(str(medmass1) + "\t" + str(upper_err) + "\t" + str(lower_err) + "\n")
    
    
    
    if not arg1_is_photometry_only:
        allRV1s, allRV1s_minerr, allRV1s_maxerr = [], [], []
        if RV_in_labels:
            if IDX_Scaling>=0 or IDX_Parallax>=0:   RVvals_result = samples[::,num_start_RVs:-1]
            else: RVvals_result = samples[::,num_start_RVs:]
            for cnt, item in enumerate(RVvals_result.T):
                allRV1s.append(np.percentile(item, 50, axis=0));   allRV1s_minerr.append(np.percentile(item, 16, axis=0));   allRV1s_maxerr.append(np.percentile(item, 84, axis=0))
                
        else:
            for aHJD in HJD_values:
                phi = ((aHJD - forced_T0)%forced_P0)/forced_P0
                allRV1s.append(Vgamma1_med + K1_med*np_sin(2*np_pi*phi));   allRV1s_minerr.append(0);   allRV1s_maxerr.append(0)
                


        lines_to_write.append("RV1:\n")
        for arvresult1, arvresult1_min, arvresult1_max, ahjd in zip(allRV1s, allRV1s_minerr, allRV1s_maxerr, HJD_values):
            if forced_K1==False:
                lines_to_write.append(str(ahjd) + "\t" + str(arvresult1) + "\t" + str(arvresult1_min) + "\t" + str(arvresult1_max) + "\n")
            else:
                lines_to_write.append(str(ahjd) + "\t" + str(arvresult1) + "\n")

    

    try: os.mkdir("out")
    except: None

    if len(sys_args)==4 and "one_by_oneMCMC" in sys_arg2:  spectrum_number = str(sys_args[-1])
    else:  spectrum_number = ""
    
    with open("out/result"+spectrum_number+".out", 'w') as output_file:
        for aline in lines_to_write:
            output_file.write(aline)


        

if sys_arg1=="ATM" or sys_arg1=="plotOnly" or arg1_is_photometry_only:
    result = open(os.getcwd()+"/out/result.out").readlines()
    allRV1s, allRV2s = [], []
    allRV1sminus, allRV2sminus =[], []
    allRV1smax, allRV2smax =[], []
    HoverHe1_med, HoverHe2_med = 0, 0
    for iii, lll in enumerate(result):
        linenew=lll.split("\n")[0]
        if "T0 " in linenew:
            T0=float(result[iii+1].split("\t")[0])
            T0_minus=float(result[iii+1].split("\t")[1])
            T0_plus=float(result[iii+1].split("\t")[2])
        elif "P " in linenew:
            Porb=float(result[iii+1].split("\t")[0])  * 60 * 60
            Porb_minus=float(result[iii+1].split("\t")[1])  * 60 * 60
            Porb_plus=float(result[iii+1].split("\t")[2])  * 60 * 60
        elif "K1" in linenew:
            K1=float(result[iii+1].split("\t")[0]) * 1000
            K1_minus=float(result[iii+1].split("\t")[1]) * 1000
            K1_plus=float(result[iii+1].split("\t")[2]) * 1000
        elif "K2" in linenew:
            K2=float(result[iii+1].split("\t")[0]) * 1000
            K2_minus=float(result[iii+1].split("\t")[1]) * 1000
            K2_plus=float(result[iii+1].split("\t")[2]) * 1000
        elif "Vg1" in linenew:
            vgamm1=float(result[iii+1].split("\t")[0]) * 1000
            vgamm1_minus=float(result[iii+1].split("\t")[1]) * 1000
            vgamm1_plus=float(result[iii+1].split("\t")[2]) * 1000
        elif "Vg2" in linenew:
            vgamm2=float(result[iii+1].split("\t")[0]) * 1000
            vgamm2_minus=float(result[iii+1].split("\t")[1]) * 1000
            vgamm2_plus=float(result[iii+1].split("\t")[2]) * 1000
        elif "RV1:" in lll:
            for cccc, ffff in enumerate(result[iii+1:]):
                if "RV2:" in ffff: break
                rrrv1_med=float(result[iii+1+cccc].split("\t")[1])
                allRV1s.append(rrrv1_med)
                allRV1sminus.append(float(result[iii+1+cccc].split("\t")[2])-rrrv1_med)
                allRV1smax.append(float(result[iii+1+cccc].split("\t")[3])-rrrv1_med)
        elif "RV2:" in lll:
            for cccc, ffff in enumerate(result[iii+1:]):
                rrrv2_med=float(result[iii+1+cccc].split("\t")[1])
                allRV2s.append(rrrv2_med)
                allRV2sminus.append(float(result[iii+1+cccc].split("\t")[2])-rrrv2_med)
                allRV2smax.append(float(result[iii+1+cccc].split("\t")[3])-rrrv2_med)
        elif "Scaling:" in lll:
            Scaling_med=float(result[iii+1].split("\t")[0])
            Scaling_minus=float(result[iii+1].split("\t")[1])
            Scaling_plus=float(result[iii+1].split("\t")[2])
            found_out_scaling=True
        elif "BBT" in linenew:
            BBT_med=float(result[iii+1].split("\t")[0])
            BBT_minus=float(result[iii+1].split("\t")[1])
            BBT_plus=float(result[iii+1].split("\t")[2])
        elif "BBR" in linenew:
            BBR_med=float(result[iii+1].split("\t")[0])
            BBR_minus=float(result[iii+1].split("\t")[1])
            BBR_plus=float(result[iii+1].split("\t")[2])



        if starType1.startswith("D") or starType1.startswith("sd") or starType1=="ELM":
            if "Teff1:" in lll:
                T1_med=float(result[iii+1].split("\t")[0])
                T1_minus=float(result[iii+1].split("\t")[1])
                T1_plus=float(result[iii+1].split("\t")[2])
            elif "Logg1:" in lll:
                logg1_med=float(result[iii+1].split("\t")[0])
                logg1_minus=float(result[iii+1].split("\t")[1])
                logg1_plus=float(result[iii+1].split("\t")[2])
            elif "H/He1:" in lll:
                HoverHe1_med=float(result[iii+1].split("\t")[0])
                HoverHe1_minus=float(result[iii+1].split("\t")[1])
                HoverHe1_plus=float(result[iii+1].split("\t")[2])
            elif "Parallax:" in lll:
                parallax_med=float(result[iii+1].split("\t")[0])
                parallax_minus=float(result[iii+1].split("\t")[1])
                parallax_plus=float(result[iii+1].split("\t")[2])
                found_out_parallax=True
        else:
            if "A1_1:" in lll:
                A1_1_med=float(result[iii+1].split("\t")[0])
                A1_1_minus=float(result[iii+1].split("\t")[1])
                A1_1_plus=float(result[iii+1].split("\t")[2])
            elif "sig1_1:" in lll:
                sig1_1_med=float(result[iii+1].split("\t")[0])
                sig1_1_minus=float(result[iii+1].split("\t")[1])
                sig1_1_plus=float(result[iii+1].split("\t")[2])
            elif "A1_2:" in lll:
                A1_2_med=float(result[iii+1].split("\t")[0])
                A1_2_minus=float(result[iii+1].split("\t")[1])
                A1_2_plus=float(result[iii+1].split("\t")[2])
            elif "sig1_2:" in lll:
                sig1_2_med=float(result[iii+1].split("\t")[0])
                sig1_2_minus=float(result[iii+1].split("\t")[1])
                sig1_2_plus=float(result[iii+1].split("\t")[2])
            
    
    
    if fit_phot_SED and (starType1.startswith("D") or starType1.startswith("sd") or starType1=="ELM"):
        if forced_Scaling==False:    Scaling_med = Scaling_med
        elif starType1=="ELM":       R1 = get_MTR(T1_med, logg=logg1_med, return_R_from_T_logg=True, loaded_Istrate=loaded_Istrate, loaded_CO=loaded_CO, loaded_Althaus=loaded_Althaus, force_CO_MTR=force_CO_MTR, ELM=True)
        elif forced_Scaling=="WD": 
            if starType1_is_DA:      R1 = get_MTR(T1_med, logg=logg1_med, return_R_from_T_logg=True, loaded_Istrate=loaded_Istrate, loaded_CO=loaded_CO, loaded_Althaus=loaded_Althaus, force_CO_MTR=force_CO_MTR)
            elif starType1=="DBA" or starType1=="DC"  or starType1=="DB":   R1 = get_MTR_DB(T1_med, logg=logg1_med)
        else: Scaling_med=forced_Scaling
        
        if IDX_R>=0: R1 = R_med
    
    else:
        Scaling_med = 1
    
    
    if want_extraBB:
        if ignore_absolute_flux_phot: parallax_med=0
        bb1 = models.BlackBody(temperature=BBT_med*u.K)
        BBwlgrid=nplinspace(theminww, themaxww, 50000)
        spectrumBB = bb1(BBwlgrid * u.AA)  #power / [area × solid angle × frequency].
        spectrumBB *= np_pi  * u.sr * (BBR_med*696340000)**2
        if fit_phot_SED:
            spectrumBB /= (1000/parallax_med*3.086e+16)**2     #  power / frequency
        
        spectrumBB_Jy = spectrumBB.to("Jy", u.spectral_density(wav=BBwlgrid*u.AA)).value
        spectrumBB_Jy *= ext.extinguish(BBwlgrid*u.AA, Ebv=reddening_Ebv)
        spectrumBB = spectrumBB.to("erg/(s cm2 Hz)", u.spectral_density(wav=BBwlgrid*u.AA)).value
        spectrumBB *= ext.extinguish(BBwlgrid*u.AA, Ebv=reddening_Ebv)
        constraintsBB=[BBwlgrid, spectrumBB_Jy]
    else: spectrumBB=0; constraintsBB=0



    if starType1.startswith("D")  or starType1.startswith("sd") or starType1=="ELM":
        if True: #for tempcnt, (temperature_star, logg_star, starType) in enumerate(zip([T1_med],[logg1_med], [starType1])):
            minval=10000;   maxval=-10000
            if starType1_is_DA:
                #if not pier_or_antoine=="pier3Dphot_antoine1Dspec":
                Grav1_N, wl_all1_N, flux1_N, Teff1_N = return_DAgrids(T1_med, logg1_med)
                #else:
                #    Grav1_N, wl_all1_N, flux1_N, Teff1_N, photGrav1_N, photwl_all1_N, photflux1_N, photTeff1_N = return_DAgrids(T1_med, logg1_med)
                    

            elif starType1=="DBA" or starType1.startswith("sd"):
                HoverHestar=HoverHe1_med;    Grav1_N, wl_all1_N, flux1_N, Teff1_N, HoverHe1_N = return_DBAgrids(T1_med, logg1_med, HoverHestar)
            
            elif starType1=="DB":
                Grav1_N, wl_all1_N, flux1_N, Teff1_N = return_DBgrids(T1_med, logg1_med)
                
            elif starType1=="DC":
                Grav1_N, wl_all1_N, flux1_N, Teff1_N = return_DCgrids(T1_med, logg1_med)
            
            elif starType1=="ELM":
                Grav1_N, wl_all1_N, flux1_N, Teff1_N = return_ELMgrids(T1_med, logg1_med)
            




    # if relevant, plot the photometric solution
    if fit_phot_SED:
        if ignore_absolute_flux_phot: parallax_med=0
        
        if star1_DA_DB_DC_ELM:
            H_over_He_values_star1, HoverHe1_value = None, None
        elif starType1=="DBA" or starType1.startswith("sd"):
            H_over_He_values_star1, HoverHe1_value = HoverHe1_N, HoverHe1_med
        
        smeared_wl, smeared_flux = Fit_phot.fit_phot_SED_single(Grav1_N, wl_all1_N, flux1_N, Teff1_N, H_over_He_values_star1, T1_med, logg1_med, HoverHe1_value, min_wl=theminww, max_wl=themaxww, starType1=starType1, R1=R1, parallax=parallax_med, red=reddening_Ebv, extraflux=constraintsBB, ignore_absolute_flux_phot=ignore_absolute_flux_phot, extinction_law = ext)
        
        
        
        
        if ignore_absolute_flux_phot:
            rchisq_phot, chisq_phot, norm_ignore_abs_flux = Fit_phot.process_photometry_in_each_pb(smeared_wl, smeared_flux, sedfilter, sed_wl, sedflux, sedfluxe, filter_dict=filter_dict, plot_solution=True, theminww_plot=theminww+50, themaxww_plot=themaxww+50, single_or_double="single", return_points_for_phot_model=False, ignore_absolute_flux_phot=ignore_absolute_flux_phot, need_air_to_vac_conversion=need_air_to_vac)
            
            result = open(os.getcwd()+"/out/result.out").readlines()
            norm_ignore_abs_found = False
            for iii, lll in enumerate(result):
                if "norm_ignore_abs_flux" in lll: norm_ignore_abs_found = True
            
            if not norm_ignore_abs_found:
                result = open(os.getcwd()+"/out/result.out", "a+")
                #result.write("norm_ignore_abs_flux:\n")
                #result.write(str(norm_ignore_abs_flux) + "\n")
                D_norm_ign = 1000/plax  *  3.086e+16
                approxR_solR = np.sqrt( D_norm_ign**2/ (1E23 * norm_ignore_abs_flux * 4*np.pi) ) / 6.957e+8
                result.write("approxR_ELM_no_absolute_flux:\n")
                result.write(str(approxR_solR) + "\n")
            
        else:
            rchisq_phot, chisq_phot = Fit_phot.process_photometry_in_each_pb(smeared_wl, smeared_flux, sedfilter, sed_wl, sedflux, sedfluxe, filter_dict=filter_dict, plot_solution=True, theminww_plot=theminww+50, themaxww_plot=themaxww+50, single_or_double="single", return_points_for_phot_model=False, ignore_absolute_flux_phot=ignore_absolute_flux_phot, need_air_to_vac_conversion=need_air_to_vac)




    if arg1_is_photometry_only:
        sys.exit()





    convolved_for_this_ref_wl, dict_model_spec = {}, {}
    # go and plot the spectra with the fits, don't plot anything with a shared wavelength, unless it's the gaussian/lorentzian fits
    for ii, (in_fi, sh_rv, ref_wl, modha, cut_lim, norm_lim, mask_out_Ha_min, mask_out_Ha_max, aHJD, inp_resolution, sigclipspec) in enumerate(zip(input_files, share_rv, reference_wl, modelHa, cut_Ha_all, normaliseHa_all, mask_out_Ha_min_all, mask_out_Ha_max_all, HJD_values, resolutions, sigma_clip)):
        if ((starType1.startswith("GG") or starType1.startswith("LL") or starType1.startswith("GL")) and sh_rv==-1) or (sh_rv==-1 and not ii in share_rv):
            norm_limits_min, norm_limits_max = norm_lim
            cut_limits_min, cut_limits_max = cut_lim
            modelHa_min, modelHa_max = modha
            
            sh_wl = share_rv[ii]
            if sh_wl == -1:  rv_med1 = allRV1s[ii]
            else:            rv_med1 = allRV1s[sh_wl]
            
            dlam1 = ref_wl*rv_med1/speed_of_light
            
            if high_RV_amp: 
                modelHa_min+=dlam1; modelHa_max+=dlam1; cut_limits_min+=dlam1; cut_limits_max+=dlam1; norm_limits_min+=dlam1; norm_limits_max+=dlam1
                
                mask_input_spectrum = ((normalised_wavelength>ref_wl+cut_limits_min)   & (normalised_wavelength<ref_wl+cut_limits_max))
                normalised_wavelength, normalised_flux, normalised_err = normalised_wavelength[mask_input_spectrum], normalised_flux[mask_input_spectrum], normalised_err[mask_input_spectrum]
            
            
            fig, (ax, ax2) = plt.subplots(2)
            
            
                    
            
            key = (ref_wl, cut_limits_min, cut_limits_max)
            if key not in dict_model_spec:
                if starType1.startswith("D")  or starType1.startswith("sd") or starType1=="ELM":
                    if star1_DA_DB_DC_ELM: model_wl1, model_spectrum_star1 = return_model_spectrum_Billinear(wl_all1_N, ref_wl, cut_limits_min, cut_limits_max, Grav1_N, flux1_N, Teff1_N, T1_med, logg1_med)
                    elif starType1=="DBA": model_wl1, model_spectrum_star1 = return_model_spectrum_DBA(wl_all1_N, ref_wl, cut_limits_min, cut_limits_max, Grav1_N, flux1_N, Teff1_N, HoverHe1_N, T1_med, logg1_med, HoverHe1_med)
                    elif starType1.startswith("sd"): model_wl1, model_spectrum_star1 = return_model_spectrum_subdwarf(wl_all1_N, ref_wl, cut_limits_min, cut_limits_max, Grav1_N, flux1_N, Teff1_N, HoverHe1_N, T1_med, logg1_med, HoverHe1_med)
                    
                    if want_extraBB:
                        model_spectrum_star1 += interp(model_wl1, BBwlgrid, spectrumBB)
                
                    dict_model_spec[key] = [model_wl1, model_spectrum_star1]
                
                else:
                    model_wl1 = nplinspace(cut_limits_min, cut_limits_max, int(cut_limits_max-cut_limits_min)*10) #+ ref_wl
                    if starType1=="GG":     model_spectrum_star1 = gauss_2x_mcmc(model_wl1, A1_1_med, sig1_1_med, A1_2_med, sig1_2_med)
                    elif starType1=="LL":   model_spectrum_star1 = lorenz_2x_mcmc(model_wl1, A1_1_med, sig1_1_med, A1_2_med, sig1_2_med)
                    elif starType1=="GL":   model_spectrum_star1 = gauss_lorentz_mcmc(model_wl1, A1_1_med, sig1_1_med, A1_2_med, sig1_2_med)
                    if starType1=="quadLorentz":
                        model_spectrum_star1 = lorentz_2x_mcmc(model_wl1, A1_1_med, sig1_1_med, 0, 1)
                    model_wl1 = model_wl1 + ref_wl
            
            if starType1.startswith("D")  or starType1.startswith("sd") or starType1=="ELM":
                model_wl1, model_spectrum_star1 = dict_model_spec[key]
            
            sh_wl = share_rv[ii]
            if sh_wl == -1:  rv_med1 = allRV1s[ii]
            else:            rv_med1 = allRV1s[sh_wl]
            
            
            
            filename = in_fi
            if "/" in filename:    filename=filename.split("/")[-1]
            normalised_wavelength = list_norm_wl_grids[ii];    normalised_flux = list_normalised_flux[ii];    normalised_err = list_normalised_err[ii]

            
            
            
            desired_range = (normalised_wavelength>ref_wl+modelHa_min)  &  (normalised_wavelength<ref_wl+modelHa_max)

            
                
            # Smear to the resolution desired
            ##interparmodel = convolve(model_spectrum_star1, Gaussian1DKernel(stddev=(ref_wl/inp_resolution)/(model_wl1[10]-model_wl1[9])  /  2.3548), boundary = 'extend')
            #kern_array = Gaussian1DKernel(stddev=(ref_wl/inp_resolution)/(model_wl1[10]-model_wl1[9])  /  2.3548).array
            #interparmodel = correlate1d(model_spectrum_star1, kern_array/kern_array.sum(), mode="nearest")
            
            
            
            
            if (ref_wl, inp_resolution) not in convolved_for_this_ref_wl:
                key = (ref_wl, inp_resolution, model_wl1[10], model_wl1[9])
            
                if key not in KERNEL_CACHE:
                    kern_array = Gaussian1DKernel(stddev=(ref_wl/inp_resolution)/(model_wl1[10]-model_wl1[9])  /  2.3548).array
                    KERNEL_CACHE[key] =  kern_array/kern_array.sum() # need to normalise to preserve flux. astropy does this automatically 
                
                convolved_for_this_ref_wl[(ref_wl, inp_resolution)] = correlate1d(model_spectrum_star1, KERNEL_CACHE[key], mode="nearest")
            
            
            interparmodel = convolved_for_this_ref_wl[(ref_wl, inp_resolution)]
            
            
            interparr = interp(normalised_wavelength, model_wl1+dlam1, interparmodel)
            
            
            if starType1=="GG" or starType1=="LL" or starType1=="GL":   interparr += 1
            
            if starType1=="quadLorentz":
                m4, m3, m2, m1, c = polyfit(normalised_wavelength-ref_wl, normalised_flux - interparr, 4)
                quad = m4 * (normalised_wavelength-ref_wl)**4  +  m3 * (normalised_wavelength-ref_wl)**3  +  m2 * np_square(normalised_wavelength-ref_wl)  +  m1*(normalised_wavelength-ref_wl)  +  c
                interparr += quad
            
            
            #mask = ((normalised_wavelength>ref_wl+cut_limits_min) & (normalised_wavelength<ref_wl+norm_limits_min)) | ((normalised_wavelength>ref_wl+norm_limits_max)   & (normalised_wavelength<ref_wl+cut_limits_max))
            
            i0, i1, i2 = np.searchsorted(normalised_wavelength, [ref_wl + cut_limits_min, ref_wl + norm_limits_min, ref_wl + norm_limits_max], side="left")
            i3 = np.searchsorted(normalised_wavelength, ref_wl + cut_limits_max, side="right")
                
                
            #try:   
            m,c = linear_fit(np.concatenate((normalised_wavelength[i0:i1], normalised_wavelength[i2:i3])), np.concatenate((interparr[i0:i1], interparr[i2:i3])))
            #    #m,c = linear_fit(normalised_wavelength[mask], interparr[mask])
            #except:
            #    m,c = linear_fit(normalised_wavelength[mask], interparr[mask])
            interparr /= (m*normalised_wavelength + c)
            
            
            mask1 = (normalised_wavelength>ref_wl+cut_limits_min) & (normalised_wavelength<ref_wl+norm_limits_min)
            mask2 = (normalised_wavelength>ref_wl+norm_limits_max) & (normalised_wavelength<ref_wl+cut_limits_max)
            
            
            
            
            normwl_to_rv = speed_of_light * (normalised_wavelength-ref_wl)/ref_wl
            
            

            mask_norm = ((normalised_wavelength>ref_wl+cut_limits_min) & (normalised_wavelength<ref_wl+norm_limits_min) ) | (normalised_wavelength<ref_wl+cut_limits_max) & ((normalised_wavelength>ref_wl+norm_limits_max))
            

            ax.plot(normalised_wavelength - ref_wl,normalised_flux, c='k')
            ax2.plot(speed_of_light * (normalised_wavelength - ref_wl)/ref_wl,normalised_flux, c='k')
            x,y =normalised_wavelength[~desired_range],  interparr[~desired_range]
            ax.plot(x[x<ref_wl] - ref_wl, y[x<ref_wl], c='b', label="_blue = Cont. model fit");    ax.plot(x[x>ref_wl] - ref_wl, y[x>ref_wl], c='b')
            ax2.plot(speed_of_light * (x[x<ref_wl] - ref_wl)/ref_wl, y[x<ref_wl], c='b', label="_blue = Cont. model fit");    ax2.plot(speed_of_light * (x[x>ref_wl] - ref_wl)/ref_wl, y[x>ref_wl], c='b')
            x, y = normalised_wavelength[mask_norm], normalised_flux[mask_norm]
            ax.plot(x[x<ref_wl] - ref_wl, y[x<ref_wl], c='r', label="_red = For normalising");    ax.plot(x[x>ref_wl] - ref_wl, y[x>ref_wl], c='r')
            ax2.plot(speed_of_light * (x[x<ref_wl] - ref_wl)/ref_wl, y[x<ref_wl], c='r', label="_red = For normalising");    ax2.plot(speed_of_light* (x[x>ref_wl] - ref_wl)/ref_wl, y[x>ref_wl], c='r',zorder=100)
            ax.plot(normalised_wavelength[desired_range] - ref_wl, interparr[desired_range], c='orange');    ax.set_title(filename)
            ax2.plot(speed_of_light * (normalised_wavelength[desired_range] - ref_wl)/ref_wl, interparr[desired_range], c='orange')
            
            if sigclipspec!=-1:
                resid = normalised_flux-interparr
                resid_in_sig = resid/np.std(np.abs(resid[desired_range]))
                clip_mask = (np.abs(resid_in_sig)>sigclipspec) & desired_range &  (np.abs(normalised_wavelength - ref_wl) > 5) #((normalised_wavelength > ref_wl+5) | (normalised_wavelength < ref_wl-5))
                ax.scatter(normalised_wavelength[clip_mask] - ref_wl, normalised_flux[clip_mask], c='r', s=4)
                ax2.scatter(speed_of_light * (normalised_wavelength[clip_mask] - ref_wl)/ref_wl, normalised_flux[clip_mask], c='r', s=4)

            if starType1=="DBA" or starType1.startswith("sd"):    ax.scatter(0,1,alpha=0, label="H/He1 = " + str(HoverHe1_med)); ax2.scatter(0,1,alpha=0, label="H/He1 = " + str(HoverHe1_med))
            
            
            ax.scatter(0,1,alpha=0, label="RV1 = " + str(np.round(rv_med1,3)));        ax2.scatter(0,1,alpha=0, label="RV1 = " + str(np.round(rv_med1,3)))
            #ax.scatter(0,1,alpha=0, label="wl = " + str(ref_wl));                 
            ax2.scatter(0,1,alpha=0, label="wl = " + str(ref_wl))
            if starType1.startswith("D")  or starType1.startswith("sd") or starType1=="ELM":
                ax.scatter(0,1,alpha=0, label="T1 = " + str(np.round(T1_med,0)));          ax2.scatter(0,1,alpha=0, label="T1 = " + str(np.round(T1_med,0)))
                ax.scatter(0,1,alpha=0, label="Logg1 = " + str(np.round(logg1_med,3)));    ax2.scatter(0,1,alpha=0, label="Logg1 = " + str(np.round(logg1_med,3)))
            ax2.set_xlabel("RV [kms-1]");
            ax.legend(loc="lower right", handlelength=0)
            #ax2.legend(loc="lower right", handlelength=0)
            trim_plot2_xvals_min, trim_plot2_xvals_max = -2500, 2500
            ax2.set_xlim(trim_plot2_xvals_min, trim_plot2_xvals_max)
            ax.set_ylim(0.3,1.2);    ax2.set_ylim(0.35,1.1)
            plt.savefig("out/"+filename.split(".dat")[0]+"_"+str(ref_wl)+".png", dpi=300)
            if ii in plot_fit and not False in plot_fit:   plt.show()
            plt.close()







    
    if plot_fancy:
        minstored=np_inf
        maxstored=minus_npinf
        import matplotlib
        import matplotlib.pyplot as plt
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
    
    
    toappendtext=[]
    #### Now plot just the shared rv combinations
    where_share_rv = (share_rv != -1)
    mask_out_Ha_min_all, mask_out_Ha_max_all = np.asarray(mask_out_Ha_min_all), np.asarray(mask_out_Ha_max_all)
    if starType1.startswith("D")  or starType1.startswith("sd") or starType1=="ELM":
        for unique_shared_rv in npunique(share_rv[where_share_rv]):
            norm_wl_combinations, normalised_flux_combinations, normalised_err_combinations = [], [], []
            if plot_fancy==False:
                fig = plt.figure()
                gs = fig.add_gridspec(2, 2)
                ax = fig.add_subplot(gs[0, :])
                ax2 = fig.add_subplot(gs[1, 0])
                ax3 = fig.add_subplot(gs[1, 1])
            else:
                fig, ax = plt.subplots()
                
            select_shared_mask = (share_rv==unique_shared_rv) | (range(len(share_rv))==unique_shared_rv)
            
            
            mask_out_Ha_min_all_combinations, mask_out_Ha_max_all_combinations  =  mask_out_Ha_min_all[select_shared_mask], mask_out_Ha_max_all[select_shared_mask]
            
            reference_wl_combinations = reference_wl[select_shared_mask]
            cut_Ha_combinations = cut_Ha_all[select_shared_mask]
            normaliseHa_combinations = normaliseHa_all[select_shared_mask]
            resolutions_combinations = resolutions[select_shared_mask]
            input_files_combinations = input_files[select_shared_mask]
            modelHa_combinations = modelHa[select_shared_mask]
            sigma_clip_combinations = sigma_clip[select_shared_mask]
            
            for cn_t_or_f, t_or_f in enumerate(select_shared_mask):    
                if t_or_f==True:
                    norm_wl_combinations.append(list_norm_wl_grids[cn_t_or_f]); normalised_flux_combinations.append(list_normalised_flux[cn_t_or_f]), normalised_err_combinations.append(list_normalised_err[cn_t_or_f])


            
            rv_med1 = allRV1s[unique_shared_rv]
            for cn_shared, (in_fi, ref_wl, modha, cut_lim, norm_lim, normalised_wavelength, normalised_flux, normalised_err, inp_resolution, mask_out_Ha_min, mask_out_Ha_max, sigclipspec) in enumerate(zip(input_files_combinations, reference_wl_combinations, modelHa_combinations, cut_Ha_combinations, normaliseHa_combinations, norm_wl_combinations, normalised_flux_combinations, normalised_err_combinations, resolutions_combinations, mask_out_Ha_min_all_combinations, mask_out_Ha_max_all_combinations, sigma_clip_combinations)):
                cut_limits_min, cut_limits_max = cut_lim
                norm_limits_min, norm_limits_max = norm_lim
                modelHa_min, modelHa_max = modha
                
                dlam1 = ref_wl*rv_med1/speed_of_light
                
                if high_RV_amp: 
                    modelHa_min+=dlam1; modelHa_max+=dlam1; cut_limits_min+=dlam1; cut_limits_max+=dlam1; norm_limits_min+=dlam1; norm_limits_max+=dlam1
                
                    mask_input_spectrum = ((normalised_wavelength>ref_wl+cut_limits_min)   & (normalised_wavelength<ref_wl+cut_limits_max))
                    normalised_wavelength, normalised_flux, normalised_err = normalised_wavelength[mask_input_spectrum], normalised_flux[mask_input_spectrum], normalised_err[mask_input_spectrum]
                
                
                key = (ref_wl, cut_limits_min, cut_limits_max)
                if key not in dict_model_spec:
                    if star1_DA_DB_DC_ELM: model_wl1, model_spectrum_star1 = return_model_spectrum_Billinear(wl_all1_N, ref_wl, cut_limits_min, cut_limits_max, Grav1_N, flux1_N, Teff1_N, T1_med, logg1_med)
                    elif starType1=="DBA": model_wl1, model_spectrum_star1 = return_model_spectrum_DBA(wl_all1_N, ref_wl, cut_limits_min, cut_limits_max, Grav1_N, flux1_N, Teff1_N, HoverHe1_N, T1_med, logg1_med, HoverHe1_med)
                    elif starType1.startswith("sd"):  model_wl1, model_spectrum_star1 = return_model_spectrum_subdwarf(wl_all1_N, ref_wl, cut_limits_min, cut_limits_max, Grav1_N, flux1_N, Teff1_N, HoverHe1_N, T1_med, logg1_med, HoverHe1_med)
                    
                    dict_model_spec[key] = [model_wl1, model_spectrum_star1]
                model_wl1, model_spectrum_star1 = dict_model_spec[key]
                
                    
                
                
                
                
                filename = in_fi
                if "/" in filename:    filename=filename.split("/")[-1]


                # Smear to the resolution desired
                #interparmodel = convolve(model_spectrum_star1, Gaussian1DKernel(stddev=(ref_wl/inp_resolution)/(model_wl1[10]-model_wl1[9])  /  2.3548), boundary = 'extend')
                
                
                if (ref_wl, inp_resolution) not in convolved_for_this_ref_wl:
                    key = (ref_wl, inp_resolution, model_wl1[10], model_wl1[9])
                
                    if key not in KERNEL_CACHE:
                        kern_array = Gaussian1DKernel(stddev=(ref_wl/inp_resolution)/(model_wl1[10]-model_wl1[9])  /  2.3548).array
                        KERNEL_CACHE[key] =  kern_array/kern_array.sum() # need to normalise to preserve flux. astropy does this automatically 
                    
                    convolved_for_this_ref_wl[(ref_wl, inp_resolution)] = correlate1d(model_spectrum_star1, KERNEL_CACHE[key], mode="nearest")
                
                
                interparmodel = convolved_for_this_ref_wl[(ref_wl, inp_resolution)]
                
                
                
                #kern_array = Gaussian1DKernel(stddev=(ref_wl/inp_resolution)/(model_wl1[10]-model_wl1[9])  /  2.3548).array
                #interparmodel = correlate1d(model_spectrum_star1, kern_array/kern_array.sum(), mode="nearest")
                
                try:
                    interparr = interp(normalised_wavelength, model_wl1+dlam1, interparmodel)
                except:
                    raise ValueError(len(model_wl1), dlam1, len(interparmodel), ref_wl)
                
                
                
                #mask = ((normalised_wavelength>ref_wl+cut_limits_min) & (normalised_wavelength<ref_wl+norm_limits_min)) | ((normalised_wavelength>ref_wl+norm_limits_max)   & (normalised_wavelength<ref_wl+cut_limits_max))
                
                i0, i1, i2 = np.searchsorted(normalised_wavelength, [ref_wl + cut_limits_min, ref_wl + norm_limits_min, ref_wl + norm_limits_max], side="left")
                i3 = np.searchsorted(normalised_wavelength, ref_wl + cut_limits_max, side="right")
                
                
                #try:
                m,c = linear_fit(np.concatenate((normalised_wavelength[i0:i1], normalised_wavelength[i2:i3])), np.concatenate((interparr[i0:i1], interparr[i2:i3])))
                #    #m,c = linear_fit(normalised_wavelength[mask], interparr[mask])
                #except Exception as eee:
                #    print(eee)
                #    m,c = linear_fit(normalised_wavelength[mask], interparr[mask])
                
                interparr /= (m*normalised_wavelength + c)
                

                mask_norm = ((normalised_wavelength>ref_wl+cut_limits_min) & (normalised_wavelength<ref_wl+norm_limits_min)) | ((normalised_wavelength>ref_wl+norm_limits_max)   & (normalised_wavelength<ref_wl+cut_limits_max))
                
                desired_range = (normalised_wavelength>ref_wl+modelHa_min)  &  (normalised_wavelength<ref_wl+modelHa_max)
                
                
                
                if plot_fancy==False:
                    offset=cn_shared*-0.3 * 1.05**cn_shared
                else:
                    offset=cn_shared*0.27 * 0.91**cn_shared
                    if ref_wl<4000:      offset-=(0.01+0.01*cn_shared)
                    #if cn_shared==6:    offset-=0.09
                    
                    mask=input_files_combinations==in_fi
                    mins, maxes = modelHa_combinations[mask].T
                    textvalmin, textvalmax = npamin(mins), npamax(maxes)
                    difference = textvalmax - textvalmin
                    
                    if np.round(ref_wl,0)==6563:   toappendtext.append([npamin(mins)+difference/25, npamax(interparr[desired_range]+offset)-0.18, r"H$\alpha$", npamin(mins), npamax(maxes)])
                    elif np.round(ref_wl,0)==4861: toappendtext.append([npamin(mins)+difference/25,npamax(interparr[desired_range]+offset)-0.1,r"H$\beta$", npamin(mins), npamax(maxes)])
                    elif np.round(ref_wl,0)==4340: toappendtext.append([npamin(mins)+difference/25,npamax(interparr[desired_range]+offset)-0.075,r"H$\gamma$", npamin(mins), npamax(maxes)])
                    elif np.round(ref_wl,0)==4102: toappendtext.append([npamin(mins)+difference/25,npamax(interparr[desired_range]+offset)-0.05-cn_shared*0.01,r"H$\delta$", npamin(mins), npamax(maxes)])
                    elif np.round(ref_wl,0)==3970: toappendtext.append([npamin(mins)+difference/25,npamax(interparr[desired_range]+offset)-0.0-cn_shared*0.01,r"H$\epsilon$", npamin(mins), npamax(maxes)])
                    elif np.round(ref_wl,0)==3889: toappendtext.append([npamin(mins)+difference/25,npamax(interparr[desired_range]+offset)+0.02-cn_shared*0.01,r"H$\zeta$", npamin(mins), npamax(maxes)])
                    elif np.round(ref_wl,0)==3835: toappendtext.append([npamin(mins)+difference/25,npamax(interparr[desired_range]+offset)+0.07-cn_shared*0.01,r"H$\eta$", npamin(mins), npamax(mins)])
                    else: name="UNDEF"
                
                
                
                
                

                if plot_fancy==False:
                    ax.plot(normalised_wavelength - ref_wl,normalised_flux + offset, c='k')
                    ax2.plot(speed_of_light * (normalised_wavelength - ref_wl)/ref_wl,normalised_flux + offset, c='k')
                    if ref_wl==npamax(reference_wl_combinations):
                        an_x = speed_of_light * (normalised_wavelength - ref_wl)/ref_wl
                        amask = (an_x>-1750) & (an_x<1750)
                        ax3.plot(an_x[amask], normalised_flux[amask] + offset, c='k')
                else:
                    mask_model = (normalised_wavelength>ref_wl+norm_limits_min) & (normalised_wavelength<ref_wl+norm_limits_max)
                    ax.plot(normalised_wavelength[mask_model] - ref_wl,normalised_flux[mask_model] + offset, c='k')
                
                x, y = normalised_wavelength[mask_norm], normalised_flux[mask_norm]
                x,y =normalised_wavelength[~desired_range],  interparr[~desired_range]
                if plot_fancy==False:
                    ax.plot(x[x<ref_wl] - ref_wl, y[x<ref_wl] + offset, c='b', label="_blue = Continued model fit")
                    ax2.plot(speed_of_light * (x[x<ref_wl] - ref_wl)/ref_wl, y[x<ref_wl] + offset, c='b', label="_blue = Continued model fit")
                    if ref_wl==npamax(reference_wl_combinations):
                        an_x = speed_of_light * (x[x<ref_wl] - ref_wl)/ref_wl
                        a_y = y[x<ref_wl] + offset
                        amask = (an_x>-1750) & (an_x<1750)
                        ax3.plot(an_x[amask], a_y[amask], c='b', label="_blue = Continued model fit")
                    ax.plot(x[x>ref_wl] - ref_wl, y[x>ref_wl] + offset, c='b')
                    ax2.plot(speed_of_light * (x[x>ref_wl] - ref_wl)/ref_wl, y[x>ref_wl] + offset, c='b')
                    if ref_wl==npamax(reference_wl_combinations):
                        an_x = speed_of_light * (x[x>ref_wl] - ref_wl)/ref_wl
                        amask = (an_x>-1750) & (an_x<1750)
                        a_y = y[x>ref_wl] + offset
                        ax3.plot(an_x[amask], a_y[amask], c='b')
                    ax.plot(x[x<ref_wl] - ref_wl, y[x<ref_wl] + offset, c='r', label="_red = For normalising")
                    ax2.plot(speed_of_light * (x[x<ref_wl] - ref_wl)/ref_wl, y[x<ref_wl] + offset, c='r', label="_red = For normalising")
                    if ref_wl==npamax(reference_wl_combinations):
                        an_x = speed_of_light * (x[x<ref_wl] - ref_wl)/ref_wl
                        amask = (an_x>-1750) & (an_x<1750)
                        a_y = y[x<ref_wl] + offset
                        ax2.plot(an_x[amask], a_y[amask], c='r', label="_red = For normalising")
                    ax.plot(x[x>ref_wl] - ref_wl, y[x>ref_wl] + offset, c='r')
                    ax2.plot(speed_of_light * (x[x>ref_wl] - ref_wl)/ref_wl, y[x>ref_wl] + offset, c='r')
                    if ref_wl==npamax(reference_wl_combinations):
                        an_x = speed_of_light * (x[x>ref_wl] - ref_wl)/ref_wl
                        amask = (an_x>-1750) & (an_x<1750)
                        a_y = y[x>ref_wl] + offset
                        ax3.plot(an_x[amask], a_y[amask], c='r')
                    ax.plot(normalised_wavelength[desired_range] - ref_wl, interparr[desired_range] + offset, c='orange')
                    ax2.plot(speed_of_light * (normalised_wavelength[desired_range] - ref_wl)/ref_wl, interparr[desired_range] + offset, c='orange')
                    if ref_wl==npamax(reference_wl_combinations):
                        an_x = speed_of_light * (normalised_wavelength[desired_range] - ref_wl)/ref_wl
                        amask = (an_x>-1750) & (an_x<1750)
                        a_y = interparr[desired_range] + offset
                        ax3.plot(an_x[amask], a_y[amask], c='orange');  ax3.text(-400,1, str(ref_wl))
                
                
                else:
                    ax.plot(normalised_wavelength[desired_range] - ref_wl, interparr[desired_range] + offset, c='r',linewidth=1.25)
                
                    # record minimum of entire plot
                    if npamin(interparr[desired_range] + offset) < minstored:
                        minstored=npamin(interparr[desired_range] + offset)
                    if npamin(normalised_flux[mask_model] + offset) < minstored:
                        minstored=npamin(normalised_flux[mask_model] + offset)
                    if npamax(interparr[desired_range] + offset) > maxstored:
                        maxstored=npamax(interparr[desired_range] + offset)
                    if npamax(normalised_flux[mask_model] + offset) > maxstored:
                        maxstored=npamax(normalised_flux[mask_model] + offset)
                    
                
                
                
                if sigclipspec!=-1:
                    resid = normalised_flux-interparr
                    resid_in_sig = resid/np.std(np.abs(resid[desired_range]))
                    clip_mask = (np.abs(resid_in_sig)>sigclipspec) & desired_range  & (np.abs(normalised_wavelength - ref_wl) > 5) #& ((normalised_wavelength > ref_wl+5) | (normalised_wavelength < ref_wl-5))
                    if plot_fancy==False:
                        ax.scatter(normalised_wavelength[clip_mask] - ref_wl, normalised_flux[clip_mask] + offset, c='r', s=4)
                        ax2.scatter(speed_of_light * (normalised_wavelength[clip_mask] - ref_wl)/ref_wl, normalised_flux[clip_mask] + offset, c='r', s=4)
                        if ref_wl==npamax(reference_wl_combinations):
                            xx=speed_of_light * (normalised_wavelength[clip_mask] - ref_wl)/ref_wl
                            amask = (xx>-1750) & (xx<1750)
                            yy=normalised_flux[clip_mask] + offset
                            ax3.scatter(xx[amask], yy[amask], c='r', s=8)
                
                
            
            
            if starType1=="DBA" or starType1.startswith("sd"):    plt.scatter(0,1,alpha=0, label="H/He1 = " + str(HoverHe1_med))
            
            if plot_fancy==False:
                ax.scatter(0,1,alpha=0, label="RV1 = " + str(np.round(rv_med1,3)));       ax2.scatter(0,1,alpha=0, label="RV1 = " + str(np.round(rv_med1,3)))
                #ax.scatter(0,1,alpha=0, label="wl = " + str(ref_wl));                
                ax2.scatter(0,1,alpha=0, label="wl = " + str(ref_wl))
                if starType1.startswith("D")  or starType1.startswith("sd")  or starType1=="ELM":
                    ax.scatter(0,1,alpha=0, label="T1 = " + str(np.round(T1_med,0)));         ax2.scatter(0,1,alpha=0, label="T1 = " + str(np.round(T1_med,0)))
                    ax.scatter(0,1,alpha=0, label="Logg1 = " + str(np.round(logg1_med,3)));   ax2.scatter(0,1,alpha=0, label="Logg1 = " + str(np.round(logg1_med,3)))
                ax.set_title(filename)
                ax3.set_xlim(-1750,1750)
                ax2.set_xlabel("RV [kms-1]");   ax3.set_xlabel("RV [kms-1]")
                ax.legend(loc='lower right', handlelength=0, fontsize=10)
                plt.savefig("out/"+filename.split(".dat")[0]+"_all_shared_rvs"+".png", dpi=300)
                if plot_fit[0] and unique_shared_rv in plot_fit and not False in plot_fit:   plt.show()
                plt.close()
            
            else:
                #ax.scatter(0,1,alpha=0, label="wl = " + str(ref_wl))
                #ax.scatter(0,1,alpha=0, label="T$_1$ = " + str(int(np.round(T1_med,-1))) +"\,$\pm$\,"+ str(int(np.round(max(T1_plus,-1*T1_minus),-1))) + "\,K")
                #ax.scatter(0,1,alpha=0, label="$\log$(g$_1$) = " + str(np.round(logg1_med,2)) +"\,$\pm$\,"+ str(np.round(max(logg1_plus,-1*logg1_minus),2)))
                #ax.scatter(0,1,alpha=0, label="V$_1$ = " + str(np.round(rv_med1,1)) +"\,$\pm$\,"+ str(np.round(max(rv_med1_max,-1*rv_med1_min),1)) + "\,km\,s$^{-1}$")
                #ax.scatter(0,1,alpha=0, label="T$_2$ = " + str(int(np.round(T2_med,-1))) +"\,$\pm$\,"+ str(int(np.round(max(T2_plus,-1*T2_minus),-1))) + "\,K")
                #ax.scatter(0,1,alpha=0, label="$\log$(g$_2$) = " + str(np.round(logg2_med,2)) +"\,$\pm$\,"+ str(np.round(max(logg2_plus,-1*logg2_minus),2)))
                #ax.scatter(0,1,alpha=0, label="V$_2$ = " + str(np.round(rv_med2,1)) +"\,$\pm$\,"+ str(np.round(max(rv_med2_max,-1*rv_med2_min),1)) + "\,km\,s$^{-1}$")
            
            
                ax.scatter(0,1,alpha=0, label="T$_1$ = " + str(int(np.round(T1_med,-1))) + r"\,K")
                ax.scatter(0,1,alpha=0, label=r"$\log$(g$_1$) = " + str(np.round(logg1_med,2)))
                if rv_med1<0:
                    ax.scatter(0,1,alpha=0, label="V$_1$ = $-$" + str(np.abs(np.round(rv_med1,1)))+r"\,km\,s$^{-1}$")
                else:
                    ax.scatter(0,1,alpha=0, label="V$_1$ = +" + str(np.round(rv_med1,1))+r"\,km\,s$^{-1}$")
            
        
                ax.set_xlabel(r"$\lambda$ [\AA]");   ax.set_ylabel("Relative flux")
            
            
                x,y,lab,xmin,xmax=np.asarray(toappendtext).T
                x,xmin,xmax=x.astype(float), xmin.astype(float), xmax.astype(float)
                ax.set_xlim(npamin(xmin), npamax(xmax))
            
            
                ax.set_ylim(minstored-0.15,maxstored+0.05)
                h, l = ax.get_legend_handles_labels()
                
            
            
                if float(l[0].split("=")[-1].split("\\")[0])<10000 and float(l[3].split("=")[-1].split("\\")[0])>10000:
                    l[0] = l[0].split("=")[0] + r"=\,\,\,  " + l[0].split("=")[1]
            
                if l[1][-2]==".":
                    l[1]=l[1]+"0"


                textvalmin, textvalmax = npamin(xmin), npamax(xmax)
                start_for_plot = textvalmin + 0.15*(textvalmax - textvalmin)
            

                ax.text(start_for_plot, minstored-0.085, l[0] + "      " + l[1] + " dex   " + l[2], fontsize=11)
            
            
            
                minBalmerText = npamin(x)
                for x,y,lab,xmin,xmax in toappendtext:
                    ax.text(minBalmerText,y,lab, fontsize=11)
            
                plt.savefig("out/"+filename.split(".dat")[0]+"_all_shared_rvs_fancy"+".pdf", dpi=300, bbox_inches="tight")
            if plot_fit[0]!=False and unique_shared_rv in plot_fit and not starType1=="quadLorentz":   raise ValueError(unique_shared_rv,plot_fit); plt.show()
            plt.close()





# TO DO:


