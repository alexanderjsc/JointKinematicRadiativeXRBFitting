import numpy as np
import matplotlib.pyplot as plt
import scipy.stats as ss
import corner
import sys
sys.path.append('/pathto/jetsimpy') # Path to the version of jetsimpy with Custom models implemented
import jetsimpy
import pickle
import tqdm

# print('jetsimpy version: {}'.format(jetsimpy.__version__))

# Read in 1535 data

# Approaching jet Data from Russell et al., 2019
flux_data_app = np.loadtxt('data/maxi_j1535_fluxes.txt')
flux_times_app=flux_data_app[:,0]
flux_freqs_app = flux_data_app[:,1]
flux_app=flux_data_app[:,2]
flux_err_app=flux_data_app[:,3]  # Convert 1 sigma to 2 sigma errors, and NOT include 5% statistical uncertainity

# approaching sep data
data_app=np.loadtxt('data/maxij1535_angular_separation_approaching.txt')
times_app=data_app[:,0]
ang_sep_app=data_app[:,1]
ang_sep_err_app= data_app[:,2] + (0.05*data_app[:,1]) # add error

# Correct flux times to agree with Francesco's kinematic model launchtime
flux_times_app = flux_times_app-(58017.4)
times_app = times_app-(58017.4)

# List of unique frequencies and assign colours to plot
unique_freqs = np.array([1.3, 5.5, 9.0, 17.0, 19.0]) # 

app_colors = ['midnightblue', 'blue', 'royalblue','deepskyblue','cyan']



def plot_parameters(params, jet_type, model_name):

    fig, axs = plt.subplots(2, 1, sharex=True, figsize=(8,8))

    # Plot upper limits first then fluxes
    for i, flux in enumerate(flux_app):
        if flux_freqs_app[i] == 1.3:
            if flux == 0.:
                axs[0].scatter(flux_times_app[i], flux_err_app[i],label='app',color=app_colors[0],marker='v')
            else: 
                axs[0].scatter(flux_times_app[i], flux_app[i],label='app',color=app_colors[0])
                axs[0].errorbar(flux_times_app[i], flux_app[i],yerr=flux_err_app[i],color=app_colors[0])

            
        elif flux_freqs_app[i] == 5.5:
            if flux == 0.:
                axs[0].scatter(flux_times_app[i], flux_err_app[i],label='app',color=app_colors[1],marker='v')
            else: 
                axs[0].scatter(flux_times_app[i], flux_app[i],label='app',color=app_colors[1])
                axs[0].errorbar(flux_times_app[i], flux_app[i],yerr=flux_err_app[i],color=app_colors[1])

            
        elif flux_freqs_app[i] == 9.0:
            if flux == 0.:
                axs[0].scatter(flux_times_app[i], flux_err_app[i],label='app',color=str(app_colors[2]),marker='v')
            else: 
                axs[0].scatter(flux_times_app[i], flux_app[i],label='app',color=app_colors[2])
                axs[0].errorbar(flux_times_app[i], flux_app[i],yerr=flux_err_app[i],color=app_colors[2])

                
        elif flux_freqs_app[i] == 17.0:
            if flux == 0.:
                axs[0].scatter(flux_times_app[i], flux_err_app[i],label='app',color=app_colors[3],marker='v')
            else: 
                axs[0].scatter(flux_times_app[i], flux_app[i],label='app',color=app_colors[3])
                axs[0].errorbar(flux_times_app[i], flux_app[i],yerr=flux_err_app[i],color=app_colors[3])

                
        elif flux_freqs_app[i] == 19.0:
            if flux == 0.:
                axs[0].scatter(flux_times_app[i], flux_err_app[i], label='app',color=app_colors[4],marker='v')
            else: 
                axs[0].scatter(flux_times_app[i], flux_app[i],label='app',color=app_colors[4])
                axs[0].errorbar(flux_times_app[i], flux_app[i],yerr=flux_err_app[i],color=app_colors[4])
        else:
            print('err')


    t_arr = np.linspace(0,400,401)

    sols = lightcurve_separation_both(params, t_arr, unique_freqs, jet_type,'plot',spreading_flag)

    axs[1].errorbar(times_app,ang_sep_app,yerr=ang_sep_err_app,marker='o',ls='',color='b')
    axs[0].plot(t_arr,sols[0][:,0],color=app_colors[0])
    axs[0].plot(t_arr,sols[0][:,1],color=app_colors[1])
    axs[0].plot(t_arr,sols[0][:,2],color=app_colors[2])
    axs[0].plot(t_arr,sols[0][:,3],color=app_colors[3])
    axs[0].plot(t_arr,sols[0][:,4],color=app_colors[4])
    axs[1].plot(t_arr,sols[1],color=app_colors[1])
    axs[0].plot(t_arr,sols[2][:,0],color=app_colors[0],linestyle='--')
    axs[0].plot(t_arr,sols[2][:,1],color=app_colors[1],linestyle='--')
    axs[0].plot(t_arr,sols[2][:,2],color=app_colors[2],linestyle='--')
    axs[0].plot(t_arr,sols[2][:,3],color=app_colors[3],linestyle='--')
    axs[0].plot(t_arr,sols[2][:,4],color=app_colors[4],linestyle='--')
    axs[0].set_yscale('log')
    axs[1].set_ylim(-1,25)
    axs[0].set_ylim(1e-2,1e1)


    plt.savefig('plots/lightcurves_{}.png'.format(model_name))
    # plt.show()

def lightcurve_separation_both(p, times_day, nu_arr, jet_type, flag, spreading_flag):

        
    log_E_iso, lf_guess, n0_guess,theta_v_guess, eps_b_guess, p_val, eps_b_guess_fs, dist_kpc = p[0],p[1],p[2],p[3],p[4], p[5], p[6], p[7]


    # parameter dictionary
    P = dict(
        Eiso = 10.**(log_E_iso),  # Isotropic equivalent energy (erg)
        lf = lf_guess,           # initial Lorentz factor
        theta_c = 2.25*(np.pi/180),      # half opening angle
        n0 = 10.**(n0_guess),        # ism number density
        eps_e = 0.5,        # epsilon_e
        eps_b = 10.**(eps_b_guess),      # epsilon_b
        p = p_val,           # electron power index
        theta_v = theta_v_guess*(np.pi/180),  # viewing angle
        d = dist_kpc*1e-3,         # luminosity distance (Mpc)
        z = 0.0000,            # redshift
        R_B = 1.,
    )

    P_FS = dict(
        Eiso = 10.**(log_E_iso),  # Isotropic equivalent energy (erg)
        lf = lf_guess,           # initial Lorentz factor
        theta_c = 2.25*(np.pi/180),      # half opening angle
        n0 = 10.**(n0_guess),        # ism number density
        eps_e = 0.5,        # epsilon_e
        eps_b = 10.**(eps_b_guess_fs),      # epsilon_b
        p = p_val,           # electron power index
        theta_v = theta_v_guess*(np.pi/180),  # viewing angle
        d = dist_kpc*1e-3,         # luminosity distance (Mpc)
        z = 0.0000,            # redshift
        R_B = 1.,
    )



    try: 
        if jet_type == 'tophat':

            # hydro simulation
            jet = jetsimpy.Jet(
                jetsimpy.TopHat(P["theta_c"], P["Eiso"], lf0=P["lf"]), # jet profile
                0.0,               # wind number density scale
                P["n0"], spread=spreading_flag, grid=jetsimpy.NorthPole(P["theta_c"], 129)           # ism number density scale
            )

        elif jet_type == 'gaussian':

            # hydro simulation
            jet = jetsimpy.Jet(
                jetsimpy.Gaussian(P["theta_c"], P["Eiso"], lf0=P["lf"]), # jet profile
                0.0,               # wind number density scale
                P["n0"], spread=spreading_flag,grid=jetsimpy.NorthPole(P["theta_c"], 129)              # ism number density scale
            )
        else:
            print('failure')
            return 0
    except:
        print('fail on: ', log_E_iso, lf_guess, n0_guess, theta_v_guess)




    if flag == 'plot':

        tday = np.linspace(0,400,401)

        tsecond = tday * 3600 * 24

        

        flux_density_app = np.zeros((len(tsecond),len(nu_arr)))
        flux_density_FS = np.zeros((len(tsecond),len(nu_arr)))

        for i, nu in enumerate(nu_arr):
            for n in range(10):
                flux_density_app[:,i] = jet.FluxDensity(tsecond,nu*1e9,P,rtol=1e-3,model="sync_RS_model") + jet.FluxDensity(tsecond,nu*1e9,P_FS,rtol=1e-3,model="sync_dnp")

                flux_density_FS[:,i] = jet.FluxDensity(tsecond,nu*1e9,P_FS,rtol=1e-3,model="sync_dnp")
                if np.isnan(flux_density_app).any():
                    continue
                else:
                    break
    

        # flux density [mas]
        separation_app = jet.Offset(
            tsecond,           # [second] observing time span
            1e9,                # [Hz]     observing frequency
            P,              # parameter dictionary
        )


        return [flux_density_app, np.abs(separation_app)/1000.,flux_density_FS]


    elif flag == 'fit':

        times_flux_app, times_sep_app, = times_day

        t_flux_app=times_flux_app*86400
        t_sep_app=times_sep_app*86400

        # flux density [mJy]

        flux_density_app = np.zeros((len(t_flux_app),len(nu_arr)))

        for i, nu in enumerate(nu_arr):
            for n in range(10):
                
                RS_app = jet.FluxDensity(t_flux_app,nu*1e9,P,rtol=1e-3,model="sync_RS_model") + jet.FluxDensity(t_flux_app,nu*1e9,P_FS,rtol=1e-3,model="sync_dnp")

                if np.isnan(RS_app).any():
                    # print('try ', n, 'for ', nu, ' is nan, repeat')
                    continue
                else:
                    flux_density_app[:,i] = RS_app
                    break




            

        # flux density [mas]
        separation_app = jet.Offset(
            t_sep_app,           # [second] observing time span
            1e9,                # [Hz]     observing frequency
            P,              # parameter dictionary
        )

        return [flux_density_app, np.abs(separation_app)/1000.]

    else:
        return 0.
    
def model_setup(theta, x, y, yerr):
    
    log_E_iso, lf_guess, n0_guess,theta_v_guess, eps_b_guess, p_val, eps_b_guess_fs, dist_kpc = theta
    parameters = log_E_iso, lf_guess, n0_guess,theta_v_guess, eps_b_guess, p_val, eps_b_guess_fs, dist_kpc

    nu_arr = unique_freqs

    flux_times_app, times_app  = x[0], x[1]
    times_day = flux_times_app, times_app

    # try:

    sols = lightcurve_separation_both(parameters, times_day, nu_arr, jet_type,'fit', spreading_flag)

    # except:
    #     print(parameters)

    model_flux_app_full = sols[0]
    model_sep_app = sols[1]

    model_flux_app = np.zeros_like(flux_app)
    

    for i in range(len(flux_app)):
        # Find the index of the frequency in unique_freqs
        freq_index = np.where(unique_freqs == flux_freqs_app[i])[0][0]
        # Assign the modeled value at this frequency and position to the new array
        model_flux_app[i] = model_flux_app_full[i, freq_index]
        
    # print('chosen fluxes: ', model_flux_app)

    args = (model_flux_app,model_sep_app)
    model = np.concatenate(args)
    
    args = [flux_app, ang_sep_app]
    y_data = np.concatenate(args)

    
    args = [flux_err_app, ang_sep_err_app] 
    y_err= np.concatenate(args)

    
    return model, y_data, y_err 

def log_likelihood(theta):
    
    try:
        model, ydata, yerr = model_setup(theta, x_data, y_data, y_err_data)

        if np.isnan(model).any():
            print('nan flux for: ', theta)
            return -np.inf
        else:
            pass

        if np.isnan(model).any():
            print('nan flux for: ', theta)
            return -np.inf
        
        chi_squared = np.sum(((ydata - model) / yerr) ** 2)
        log_like = -0.5 * np.sum(np.log(2 * np.pi * yerr ** 2)) - 0.5 * chi_squared
        
         

        return log_like
    
    except RuntimeError as e:
        if "Optimizer doesn't converge" in str(e):
            print(f"Optimizer convergence failed for parameters: {theta}")
            print(f"Error: {e}")
            return -1e10  # Return a very bad log-likelihood to penalize this parameter set
        else:
            raise  # Re-raise other RuntimeErrors
    except Exception as e:
        print(f"Unexpected error in log_likelihood for parameters {theta}: {e}")
        return -1e10

def chi_squared(theta):
    

    model, ydata, yerr = model_setup(theta, x_data, y_data, y_err_data)

    if np.isnan(model).any():
        print('nan flux for: ', theta)
        return -np.inf
    else:
        pass
    if np.isnan(model).any():
        print('nan flux for: ', theta)
        return -np.inf
    
    #  Not no weighting anymore.
    chi_squared = np.sum(((ydata - model) / yerr) ** 2)


    return chi_squared

def prior_transformation(theta):
    
#     log_E_iso, lf_guess, n0_guess,theta_v_guess, eps_b_guess, p_val

    # Truncated Normal
    m, s = 4.1, 0.6  # mean and standard deviation
    low, high = 3.5, 6.7 # lower and upper bounds

    return np.array([10.*theta[0] + 40., theta[1]*100., (8.*theta[2])-8.,  np.degrees(np.arccos(1 - theta[3])),(theta[4]*7.7)-8.,(theta[5]*2.)+2.2,(theta[6]*7.7)-8.,ss.truncnorm.ppf(theta[7], low_n, high_n, loc=m, scale=s)])

model_name = 'Model_Test_1535'
jet_type = 'tophat'
spreading_flag = False
x_data = [flux_times_app, times_app]
y_data = [flux_app, ang_sep_app]
y_err_data = [flux_err_app, ang_sep_err_app]


# Uncomment below for run
import dynesty

print('dynesty version: {}'.format(dynesty.__version__))

nlive = 1024      # number of live points
bound = 'multi'   # use MutliNest algorithm for bounds
ndims = 8      # two parameters
sample = 'rwalk'   # uniform sampling
tol = 0.001      # the stopping criterion
maxcall=500000000

from dynesty import NestedSampler
import multiprocess
from multiprocess import Pool
pool = multiprocess.Pool(9)

# # Uncomment below if you want to restore an earlier sampling run
# sampler = NestedSampler.restore('checkpoints/dynesty.save')
# # resume
# sampler.run_nested(resume=True)

# print('Trying to find earlier Run')
# # restore our sampler
# with Pool(9) as pool:
#     sampler = NestedSampler.restore('checkpoints/{}.save'.format(model_name), pool = pool)
#     print('Restarting earlier run')
#     sampler.run_nested(checkpoint_file='checkpoints/{}.save'.format(model_name),resume=True,print_progress=True,dlogz=tol) # 



with Pool(9) as pool:
    sampler = NestedSampler(log_likelihood, prior_transformation,
                            ndims, pool = pool,queue_size=10, bound=bound, sample=sample )
    print('Begin new Run')

    sampler.run_nested(dlogz=tol, print_progress=True, maxcall=maxcall,checkpoint_file='checkpoints/{}.save'.format(model_name),resume=True) 

res = sampler.results
logZ = res.logz[-1]
logZerr = res.logzerr[-1]
print("log(Z) = {} ± {}".format(logZ, logZerr))

# draw posterior samples
from dynesty.utils import resample_equal
weights = np.exp(res['logwt'] - res['logz'][-1])
postsamples = resample_equal(res.samples, weights)

print('Number of posterior samples is {}'.format(postsamples.shape[0]))
print('Log marginalised likelihood is {}'.format(logZ))

# Save our results
# open a file, where you ant to store the data
res_storage = open('results/{}'.format(model_name), 'wb')
# dump information to that file
pickle.dump(res, res_storage)
# close the file
res_storage.close()


best_fit = []
std_best_fit = []

for i in range(ndims):
    best_fit.append(np.mean(postsamples[:,i]))
    std_best_fit.append(np.std(postsamples[:,i]))

print(best_fit)
print(std_best_fit)

chi_squared_val = chi_squared(best_fit)
log_like_val = log_likelihood(best_fit)

reduced_chi = chi_squared_val/(79-ndims)
BIC_val = 79*ndims - 2*log_like_val

print("Log-like = {}".format(log_like_val))
print("Chi-Squared = {}".format(chi_squared_val))

with open("results/results.txt", "a") as text_file:
    print("\nModel_name: {}".format(model_name), file=text_file)
    print("Best fit: {}".format(best_fit), file=text_file)
    print("STD best fit: {}".format(std_best_fit), file=text_file)
    print('Log marginalised likelihood is {}'.format(logZ), file=text_file)
    print("log(Z) = {} ± {}".format(logZ, logZerr), file=text_file)
    print("Chi-Squared = {}".format(chi_squared_val), file=text_file)
    print("Reduced Chi-Squared = {}".format(reduced_chi), file=text_file)
    print("Log-like = {}".format(log_like_val), file=text_file)
    print('BIC= {}'.format(BIC_val), file=text_file)



plot_parameters(best_fit, jet_type, model_name)

def plot_parameters_fancy(params, jet_type, model_name):

    fig, axs = plt.subplots(2, 1, sharex=True, figsize=(10,8))
    plt.style.use("seaborn-v0_8")
    plt.rc('text', usetex=True)
    plt.rc('font', family='serif')


    # Plot upper limits first then fluxes
    for i, flux in enumerate(flux_app):
        if flux_freqs_app[i] == 1.3:
            if flux == 0.:
                axs[0].scatter(flux_times_app[i], flux_err_app[i],label='app',color=app_colors[0],marker='v')
            else: 
                axs[0].scatter(flux_times_app[i], flux_app[i],label='app',color=app_colors[0])
                axs[0].errorbar(flux_times_app[i], flux_app[i],yerr=flux_err_app[i],color=app_colors[0], capsize=2, elinewidth=0.5, markeredgewidth=0.5, markersize=8, markeredgecolor='black', zorder=10,ecolor=app_colors[0])

            
        elif flux_freqs_app[i] == 5.5:
            if flux == 0.:
                axs[0].scatter(flux_times_app[i], flux_err_app[i],label='app',color=app_colors[1],marker='v')
            else: 
                axs[0].scatter(flux_times_app[i], flux_app[i],label='app',color=app_colors[1])
                axs[0].errorbar(flux_times_app[i], flux_app[i],yerr=flux_err_app[i],color=app_colors[1], capsize=2, elinewidth=0.5, markeredgewidth=0.5, markersize=8, markeredgecolor='black', zorder=10,ecolor=app_colors[1])

            
        elif flux_freqs_app[i] == 9.0:
            if flux == 0.:
                axs[0].scatter(flux_times_app[i], flux_err_app[i],label='app',color=str(app_colors[2]),marker='v')
            else: 
                axs[0].scatter(flux_times_app[i], flux_app[i],label='app',color=app_colors[2])
                axs[0].errorbar(flux_times_app[i], flux_app[i],yerr=flux_err_app[i],color=app_colors[2], capsize=2, elinewidth=0.5, markeredgewidth=0.5, markersize=8, markeredgecolor='black', zorder=10,ecolor=app_colors[2])

                
        elif flux_freqs_app[i] == 17.0:
            if flux == 0.:
                axs[0].scatter(flux_times_app[i], flux_err_app[i],label='app',color=app_colors[3],marker='v')
            else: 
                axs[0].scatter(flux_times_app[i], flux_app[i],label='app',color=app_colors[3])
                axs[0].errorbar(flux_times_app[i], flux_app[i],yerr=flux_err_app[i],color=app_colors[3], capsize=2, elinewidth=0.5, markeredgewidth=0.5, markersize=8, markeredgecolor='black', zorder=10,ecolor=app_colors[3])

                
        elif flux_freqs_app[i] == 19.0:
            if flux == 0.:
                axs[0].scatter(flux_times_app[i], flux_err_app[i], label='app',color=app_colors[4],marker='v')
            else: 
                axs[0].scatter(flux_times_app[i], flux_app[i],label='app',color=app_colors[4])
                axs[0].errorbar(flux_times_app[i], flux_app[i],yerr=flux_err_app[i],color=app_colors[4], capsize=2, elinewidth=0.5, markeredgewidth=0.5, markersize=8, markeredgecolor='black', zorder=10,ecolor=app_colors[4])
        else:
            print('err')


    t_arr = np.linspace(0,400,401)

    sols = lightcurve_separation_both(params, t_arr, unique_freqs, jet_type,'plot',spreading_flag)

    axs[1].errorbar(times_app,ang_sep_app,yerr=ang_sep_err_app,marker='o',ls='',color=app_colors[2], capsize=2, elinewidth=0.5, markeredgewidth=0.5, markersize=8, markeredgecolor='black', zorder=10,ecolor='black')
    axs[0].plot(t_arr,sols[0][:,0],color=app_colors[0], markeredgewidth=0.5, markersize=8, markeredgecolor='black', zorder=10)
    axs[0].plot(t_arr,sols[0][:,1],color=app_colors[1], markeredgewidth=0.5, markersize=8, markeredgecolor='black', zorder=10)
    axs[0].plot(t_arr,sols[0][:,2],color=app_colors[2], markeredgewidth=0.5, markersize=8, markeredgecolor='black', zorder=10)
    axs[0].plot(t_arr,sols[0][:,3],color=app_colors[3], markeredgewidth=0.5, markersize=8, markeredgecolor='black', zorder=10)
    axs[0].plot(t_arr,sols[0][:,4],color=app_colors[4], markeredgewidth=0.5, markersize=8, markeredgecolor='black', zorder=10)
    axs[1].plot(t_arr,sols[1],color=app_colors[2], markeredgewidth=0.5, markersize=8, markeredgecolor='black', zorder=10)
    axs[0].plot(t_arr,sols[2][:,0],color=app_colors[0], markeredgewidth=0.5, markersize=8, markeredgecolor='black', zorder=10,linestyle='--')
    axs[0].plot(t_arr,sols[2][:,1],color=app_colors[1], markeredgewidth=0.5, markersize=8, markeredgecolor='black', zorder=10,linestyle='--')
    axs[0].plot(t_arr,sols[2][:,2],color=app_colors[2], markeredgewidth=0.5, markersize=8, markeredgecolor='black', zorder=10,linestyle='--')
    axs[0].plot(t_arr,sols[2][:,3],color=app_colors[3], markeredgewidth=0.5, markersize=8, markeredgecolor='black', zorder=10,linestyle='--')
    axs[0].plot(t_arr,sols[2][:,4],color=app_colors[4], markeredgewidth=0.5, markersize=8, markeredgecolor='black', zorder=10,linestyle='--')
    axs[0].set_yscale('log')
    axs[1].set_ylim(-1,25)
    axs[0].set_ylim(1e-2,5e0)
    axs[0].set_ylabel('Flux [mJy]',fontsize =16)
    axs[1].set_ylabel('Separation [arcsec]',fontsize =16)
    axs[1].set_xlabel('Time [MJD - 58017.4]',fontsize =16)
    mjd_correction = 17.4
    x_hims1 = 7.27 - mjd_correction
    x_sims2 = 14.18- mjd_correction
    x_hard1 = 44- mjd_correction
    x_ims_1 = 54- mjd_correction
    x_soft = 60- mjd_correction
    x_ims_2 = 233- mjd_correction
    x_hard2 = 237- mjd_correction

    axs[1].axvspan(0-mjd_correction, x_hims1, color='white')
    axs[1].axvspan(x_hims1, x_sims2, color='darkgray')
    axs[1].axvspan(x_sims2, x_hard1, color='gainsboro')
    axs[1].axvspan(x_hard1, x_ims_1, color='white')
    axs[1].axvspan(x_ims_1, x_soft, color='silver')
    axs[1].axvspan(x_soft, x_ims_2, color='seashell')
    axs[1].axvspan(x_ims_2, x_hard2, color='silver')

    plt.axvline(x=x_hims1, color='dimgray', linestyle='-', linewidth=0.6)
    plt.axvline(x=x_sims2, color='dimgray', linestyle='-', linewidth=0.6)
    plt.axvline(x=x_hard1, color='dimgray', linestyle='-', linewidth=0.6)
    plt.axvline(x=x_ims_1, color='dimgray', linestyle='-', linewidth=0.6)
    plt.axvline(x=x_soft, color='dimgray', linestyle='-', linewidth=0.6)
    plt.axvline(x=x_ims_2, color='dimgray', linestyle='-', linewidth=0.6)

    axs[0].tick_params(axis ='both',which='both',direction = 'in', top=False, right=True, labelsize = 16, pad=2)
    axs[1].tick_params(axis ='both',which='both',direction = 'in', top=True, right=True, labelsize = 16, pad=2)
    plt.minorticks_on()



    plt.savefig('lc_{}.png'.format(model_name))
    # plt.show()
    return 0

plot_parameters_fancy(best_fit, jet_type, model_name)

my_labels = [r"${\rm log}_{10} E_{\rm iso}$", r"$\Gamma_0$", r"${\rm log}_{10} n_{\rm ism}$",  r"$\theta_{\rm obs}$", r"${\rm log}_{10} \epsilon_{\rm B, RS}$",r"$p$", r"${\rm log}_{10} \epsilon_{\rm B, FS}$", "D [kpc]"] 


fig = corner.corner(postsamples,
    dpi=300, 
    labels=my_labels,
    smooth=0.95,
    quantiles=[0.16,0.5,0.84],
    # levels=[0.16,0.84],
    levels=([1 - np.exp(-0.5), 1 - np.exp(-2), 1 - np.exp(-9 / 2.)]),
    # quantiles=[0.02275, 0.5, 0.97725],
    color='#0072C1',
    truth_color='tab:orange',
    show_titles=True,
    title_kwargs={"fontsize": 16},
    label_kwargs={"fontsize": 26},
    truths=best_fit,
    plot_density=False, 
    plot_datapoints=True, 
    fill_contours=True,
    max_n_ticks=2,
    bins=20,
    labelpad=0.00)

for ax in fig.get_axes():
    #ax.tick_params(axis='both', which='major', labelsize=14)
    #ax.tick_params(axis='both', which='minor', labelsize=12)    
    ax.tick_params(axis='both', labelsize=14)

plt.savefig('corner_{}_{}.png'.format(ndims,model_name))





