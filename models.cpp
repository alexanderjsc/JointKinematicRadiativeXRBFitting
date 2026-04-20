#include "models.h"
#include <iostream>
#include <fstream> // refreport

void Models::registerEmissivity() {
    // The template of a emissivity model:
    //
    // emissivity_models["model_name"] = [](    // "model_name" is the keyword used from Python side
    //    const double nu,               // frequency
    //    const Dict& P,                 // parameter dictionary from Python side
    //    const Blast& blast,            // an object that contains all fluid element properties
    // ) {
    //
    //     ...
    //
    //     return emissivity;            // return value must be a "double"
    // };

    // ---------- default radiation model (Sari 1998) ---------- //
    emissivity_models["sync"] = [&](const double nu, const Dict& P, const Blast& blast) {
        // std::cout << "sync called." << std::endl << std::flush;
        double eps_e = P.at("eps_e");
        double eps_b = P.at("eps_b");
        double p = P.at("p");
        
        double n_blast = blast.n_blast;
        double t = blast.t;
        double gamma = blast.gamma;
        double e = blast.e_density;
    
        double emissivity;
        double gamma_m, gamma_c, B, nu_m, nu_c, e_p;
        
        gamma_m = (p - 2.0) / (p - 1.0) * (eps_e * MassP / MassE * (gamma - 1.0));
        B = std::sqrt(8.0 * PI * eps_b * e);
        gamma_c = 6.0 * PI * MassE * gamma * CSpeed / SigmaT / B / B / t;
        nu_m = 3.0 * ECharge * B * gamma_m * gamma_m / 4.0 / PI / CSpeed / MassE;
        nu_c = 3.0 * ECharge * B * gamma_c * gamma_c / 4.0 / PI / CSpeed / MassE;
        e_p = std::sqrt(3.0) * ECharge * ECharge * ECharge * B * n_blast / MassE / CSpeed / CSpeed;

        if (nu_m < nu_c) {
            if (nu < nu_m) {
                emissivity = e_p * std::cbrt(nu / nu_m);
            }
            else if (nu < nu_c) {
                emissivity = e_p * std::pow(nu / nu_m, - (p - 1) / 2.0);
            }
            else {
                emissivity = e_p * std::pow(nu_c / nu_m, - (p - 1) / 2.0) * std::pow(nu / nu_c, - p / 2);
            }
        }
        else {
            if (nu < nu_c) {
                emissivity = e_p * std::cbrt(nu / nu_c);
            }
            else if (nu < nu_m) {
                emissivity = e_p / std::sqrt(nu / nu_c);
            }
            else {
                emissivity = e_p / std::sqrt(nu_m / nu_c) * std::pow(nu / nu_m, - p / 2);
            }
        }
        return emissivity;
    };


     // ---------- RS_model with New Corrections ---------- //
    emissivity_models["sync_RS_model"] = [&](const double nu, const Dict& P, const Blast& blast) {
        // std::cout << "RS called." << std::endl << std::flush;
        // First get the model parameters
        double eps_e = P.at("eps_e");
        double eps_b = P.at("eps_b");
        double p = P.at("p");
        double E_iso_0 = P.at("Eiso");
        double n_ism = P.at("n0");
        double dist = P.at("d");
        double theta_v = P.at("theta_v");
        double Gamma0 = P.at("lf");
        double R_B = P.at("R_B");
        // Next get jetsimpy blast wave properties
        double t_burst = blast.t;
        double gamma = blast.gamma;
        double dR = blast.dR*R_B;         
        double R = blast.R;       
        double beta = blast.beta;
    
        double F_nu;
        double emissivity;
        // double gamma_m, gamma_c, B, nu_m, nu_c, e_p;

        if (t_burst == 0) {
            return 0.;
        }
    

        // Convert from burster time to observer time (e.g. Eq. 38 in jetsimpy code paper)
        double t = t_burst - (cos(theta_v)*(R/CSpeed));
        // std::cout << "time: " << t_burst/86400. << std::endl << std::flush;

        // Energy conversion ( E_0 is E_iso, source: Gao et al., 2013)
        double E_0 = E_iso_0; //* ((1.0 - cos(theta_core)) / 2.0);

        // Time at which reverse shock finishes crossing

        double drdt_initial = CSpeed* ( ((sqrt(1. - pow(Gamma0,-2.)))/pow(Gamma0,-2.)) + pow(Gamma0,2.) + 1.);
        double t_deceleration = (pow((3.0 * E_0) / (4.0 * M_PI * n_ism * MassP * Gamma0 * (Gamma0 - 1.) * pow(CSpeed, 2.0)), 1.0 / 3.0))/(drdt_initial);


        // double t_deceleration = pow((3.0 * E_0) / (16.0 * M_PI * n_ism * MassP * pow(Gamma0, 8.0) * pow(CSpeed, 5.0)), 1.0 / 3.0);

        // std::cout.flush();
        // std::cout << "t_dec_real: " << t_dec_real << std::endl << std::flush;
        // std::cout << "t_dec_before: " << t_deceleration << std::endl << std::flush;
        // std::cout.flush();

        // Factors for thin reverse shock, referencing Gao et al. (2013)
        double g_p = pow(((p - 2.) / (p - 1.)), 2.0);
        double g_23 = pow(((2.3 - 2.) / (2.3 - 1.)), 2.0);
        
        // Gamma function computations for various factors
        double f_p = (tgamma((3.0 * p + 22.0) / 12.0) * tgamma((3.0 * p + 2.0) / 12.0)) / 
                    (tgamma((3.0 * p + 19.0) / 12.0) * tgamma((3.0 * p - 1.0) / 12.0));
        double f_23 = (tgamma((3.0 * 2.3 + 22.0) / 12.0) * tgamma((3.0 * 2.3 + 2.0) / 12.0)) / 
                    (tgamma((3.0 * 2.3 + 19.0) / 12.0) * tgamma((3.0 * 2.3 - 1.0) / 12.0));


        // gi_p and other related factors
        double gi_p = ((p - 2.) / (p - 1.)) * pow(p + 1, 3.0 / 5.0) * pow(f_p, 3.0 / 5.0);
        double gi_23 = ((2.3 - 2) / (2.3 - 1)) * pow(2.3 + 1, 3.0 / 5.0) * pow(f_23, 3.0 / 5.0);
        
        double gii_p = 4.1 * pow(10.0, -360.0 / (p + 4.0)) * pow((p - 2) / (p - 1), (2.0 * p - 2.0) / (p + 4.0)) * 
                    pow(p + 1, 2.0 / (p + 4.0)) * pow(f_p, 2.0 / (p + 4.0));
        double gii_23 = 4.1 * pow(10.0, -360.0 / (2.3 + 4.0)) * pow((2.3 - 2) / (2.3 - 1), (2.0 * 2.3 - 2.0) / (2.3 + 4.0)) * 
                        pow(2.3 + 1, 2.0 / (2.3 + 4.0)) * pow(f_23, 2.0 / (2.3 + 4.0));
        
        double giii_p = pow(p + 1, 3.0 / 5.0) * pow(f_p, 3.0 / 5.0);
        double giii_23 = pow(2.3 + 1, 3.0 / 5.0) * pow(f_23, 3.0 / 5.0);
        
        double gxv_p = (p - 1.) / (p - 2.) * pow(p + 1, 3.0 / 5.0) * pow(f_p, 3.0 / 5.0);
        double gxv_23 = (2.3 - 1.) / (2.3 - 2.) * pow(2.3 + 1, 3.0 / 5.0) * pow(f_23, 3.0 / 5.0);

        double gxvi_p = 8.3 * pow(10.0, -22.0 / (p + 4.0)) * pow((p - 2.) / (p - 1.), (2.0 * p - 2.0) / (p + 4.0)) * 
                        pow(p + 1, 2.0 / (p + 4.0)) * pow(f_p, 2.0 / (p + 4.0));
        double gxvi_23 = 8.3 * pow(10.0, -22.0 / (2.3 + 4.0)) * pow((2.3 - 2) / (2.3 - 1), (2.0 * 2.3 - 2.0) / (2.3 + 4.0)) * 
                        pow(2.3 + 1, 2.0 / (2.3 + 4.0)) * pow(f_23, 2.0 / (2.3 + 4.0));


        // Pre-crossing regime equations
        double nu_m_pre = 1.9e12 * (g_p / g_23) * pow(E_0 / 1e52, -2.0) * pow(Gamma0 / 1e2, 18.0) * pow(n_ism, 5.0 / 2.0) * pow(eps_e / 0.1, 2.0) * sqrt(eps_b / 0.01) * pow(t / 1e2, 6.0);
        double nu_c_pre = 4.1e16 * pow(Gamma0 / 1e2, -4.0) * pow(n_ism, -3.0 / 2.0) * pow(eps_b / 0.01, -3.0 / 2.0) * pow(t / 1e2, -2.0);
        double nu_a_1_pre = 1.0e13 * (gi_p / gi_23) * pow(E_0 / 1e52, 13.0 / 10.0) * pow(Gamma0 / 1e2, -36.0 / 5.0) * pow(n_ism,-0.5) * 
                            pow(eps_e / 0.1, -1.0) * pow(eps_b / 0.01, 1.0 / 5.0) * pow(t / 1e2, -33.0 / 10.0);
        double nu_a_2_pre = 4.7e12 * (gii_p / gii_23) * pow(E_0 / 1e52, (3.0 - 2.0 * p) / (p + 4.0)) * 
                            pow(Gamma0 / 1e2, (18.0 * p - 12.0) / (p + 4.0)) * pow(n_ism, (5.0 * p) / (2.0 * p + 8.0)) * 
                            pow(eps_e / 0.1, (2.0 * p - 2.0) / (p + 4.0)) * pow(eps_b / 0.01, (p + 2.0) / (2.0 * (p + 4.0))) * pow(t / 1e2, (6.0 * p + 12.0) / (p + 4.0));

        double nu_a_3_pre = 7.0e10 * (giii_p / giii_23) * pow(E_0 / 1e52, 3.0 / 10.0) * pow(Gamma0 / 1e2, 19.0 / 5.0) * pow(n_ism, 3.0 / 2.0) *
                            pow(eps_b / 0.01, 6.0 / 5.0) * pow(t / 1e2, 7.0 / 10.0);
                            

        double Fnu_max_pre = 9.1e5 * pow(E_0 / 1e52, 1.0 / 2.0) * pow(Gamma0 / 1e2, 5.0) * n_ism * pow(eps_b / 0.01, 1.0 / 2.0) * pow(t / 1e2, 3.0 / 2.0) * 
                         pow(dist / 1e28, -2.0);


        // Post-crossing regime equations
        double nu_m_post = 8.5e11 * (g_p / g_23) * pow(E_0 / 1e52, 18.0 / 35.0) * pow(Gamma0 / 1e2, -74.0 / 35.0) * pow(n_ism, -1.0 / 70.0) *
                    pow(eps_e / 0.1, 2.0) * pow(eps_b / 0.01, 1.0 / 2.0) * pow(t / 1e2, -54.0 / 35.0);

        double nu_cut_post = 4.3e16 * pow(E_0 / 1e52, -16.0 / 105.0) * pow(Gamma0 / 1e2, -292.0 / 105.0) * pow(n_ism, -283.0 / 210.0) * 
                        pow(eps_b / 0.01, -3.0 / 2.0) * pow(t / 1e2, -54.0 / 35.0);

        double nu_a_1_post = 1.4e13 * (gxv_p / gxv_23) * pow(E_0 / 1e52, 69.0 / 175.0) * pow(Gamma0 / 1e2, 8.0 / 175.0) * pow(n_ism, 71.0 / 175.0) *
                        pow(eps_e / 0.1, -1.0) * pow(eps_b / 0.01, 1.0 / 5.0) *pow(t / 1e2, -102.0 / 175.0);

        double nu_a_2_post = 3.7e12 * (gxvi_p / gxvi_23) * pow(E_0 / 1e52, (18.0 * p + 58.0) / (35.0 * p + 140.0)) * pow(Gamma0 / 1e2, (-74.0 * p - 44.0) / (35.0 * (p + 4.0))) *
                        pow(n_ism, (94.0 - p) / (70.0 * p + 280.0)) * pow(eps_e / 0.1, (2.0 * p - 2.0) / (p + 4.0)) * pow(eps_b / 0.01, (p + 2.0) / (2.0 * p + 8.0)) * pow(t / 1e2, -(54.0 * p + 104.0) / (35.0 * p + 140.0));

        double Fnu_max_post = 7e5 * pow(E_0 / 1e52, 139.0 / 105.0) * pow(Gamma0 / 1e2, -167.0 / 105.0) * pow(n_ism, 37.0 / 210.0) * pow(eps_b / 0.01, 1.0 / 2.0) * 
                        pow(t / 1e2, -34.0 / 35.0) * pow(dist / 1e28, -2.0);



        // During shock crossing
        if (t < t_deceleration) {
            // Case 1: nu_a_1_pre < nu_m_pre < nu_c_pre
            if (nu_a_1_pre < nu_m_pre && nu_m_pre < nu_c_pre) {
                // std::cout << "Slow - thin" << std::endl << std::flush;
                if (nu < nu_a_1_pre) {
                    F_nu = Fnu_max_pre * pow(nu_a_1_pre / nu_m_pre, 1.0 / 3.0) * pow(nu / nu_a_1_pre, 2.0);
                } else if (nu_a_1_pre < nu && nu < nu_m_pre) {
                    F_nu = Fnu_max_pre * cbrt(nu / nu_m_pre);
                } else if (nu_m_pre < nu && nu < nu_c_pre) {
                    F_nu = Fnu_max_pre * pow(nu / nu_m_pre, -(p - 1) / 2.0);
                } else {
                    F_nu = Fnu_max_pre * pow(nu_c_pre / nu_m_pre, -(p - 1) / 2.0) * pow(nu / nu_c_pre, -p / 2.0);
                }
            }


            // Case 2: nu_a_3_pre < nu_c_pre < nu_m_pre
            else if (nu_a_3_pre < nu_c_pre && nu_c_pre < nu_m_pre) {
                if (nu < nu_a_3_pre) {
                    F_nu = Fnu_max_pre * pow(nu_a_3_pre / nu_c_pre, 1.0 / 3.0) * pow(nu / nu_a_3_pre, 2.0);
                } else if (nu_a_3_pre < nu && nu < nu_c_pre) {
                    F_nu = Fnu_max_pre * cbrt(nu / nu_c_pre);
                } else if (nu_c_pre < nu && nu < nu_m_pre) {
                    F_nu = Fnu_max_pre * pow(nu / nu_c_pre, -1.0 / 2.0);
                } else {
                    F_nu = Fnu_max_pre * pow(nu_m_pre / nu_c_pre, -1.0 / 2.0) * pow(nu / nu_m_pre, -p / 2.0);
                }
            }

            
            // Case 3: nu_m_pre < nu_a_2_pre < nu_c_pre
            else if (nu_m_pre < nu_a_2_pre && nu_a_2_pre < nu_c_pre) {
                // std::cout << "Slow - absorbed" << std::endl << std::flush;
                if (nu < nu_m_pre) {
                    F_nu = Fnu_max_pre * pow(nu_m_pre / nu_a_2_pre, (p + 4.0) / 2.0) * pow(nu / nu_m_pre, 2.0);
                } else if (nu_m_pre < nu && nu < nu_a_2_pre) {
                    F_nu = Fnu_max_pre * pow(nu_a_2_pre / nu_m_pre, -(p - 1.0) / 2.0) * pow(nu / nu_a_2_pre, 5.0 / 2.0);
                } else if (nu_a_2_pre < nu && nu < nu_c_pre) {
                    // std::cout << "Slow absorbed but thin - pre" << std::endl << std::flush;
                    F_nu = Fnu_max_pre * pow(nu / nu_m_pre, -(p - 1.0) / 2.0);
                } else {
                    F_nu = Fnu_max_pre * pow(nu_c_pre / nu_m_pre, -(p - 1.0) / 2.0) * pow(nu / nu_c_pre, -p / 2.0);
                }
            }
            // Case 4: nu_a_3_pre > nu_c_pre
            else if (nu_a_2_pre > nu_c_pre || nu_a_3_pre > nu_c_pre)  {
                // std::cout << "Case 4" << std::endl << std::flush;
                // Absorption higher than pre cutoff - not defined in model
                F_nu = 0.0;
            } else {
                // std::cout << "Something weird..." << std::endl;
                F_nu = 0.0;
            }
        }
        // Post shock crossing
        else if (t >= t_deceleration) {
            
            // Case 1: nu_a_1_post < nu_m_post < nu_cut_post
            if (nu_a_1_post < nu_m_post && nu_m_post < nu_cut_post) {
                // std::cout << "Slow thin - post" << std::endl << std::flush;
                if (nu < nu_a_1_post) {
                    F_nu = Fnu_max_post * pow(nu_a_1_post / nu_m_post, 1.0 / 3.0) * pow(nu / nu_a_1_post, 2.0);
                } else if (nu_a_1_post < nu && nu < nu_m_post) {
                    F_nu = Fnu_max_post * cbrt(nu / nu_m_post);
                } else if (nu_m_post < nu && nu < nu_cut_post) {
                    F_nu = Fnu_max_post * pow(nu / nu_m_post, -(p - 1.0) / 2.0);
                } else {
                    F_nu = Fnu_max_post * pow(nu_cut_post / nu_m_post, -(p - 1.0) / 2.0) * pow(nu / nu_cut_post, -p / 2.0);
                }
            }
            // SKIPPED fast cooling branch

            // Case 3: nu_m_post < nu_a_2_post < nu_cut_post
            else if (nu_m_post < nu_a_2_post && nu_a_2_post < nu_cut_post) { // Note additional OR here to fix issue
                // std::cout << "Slow absorbed - post" << std::endl << std::flush;
                if (nu < nu_m_post) {
                    F_nu = Fnu_max_post * pow(nu_m_post / nu_a_2_post, (p + 4.0) / 2.0) * pow(nu / nu_m_post, 2.0);
                } else if (nu_m_post < nu && nu < nu_a_2_post) {
                    F_nu = Fnu_max_post * pow(nu_a_2_post / nu_m_post, -(p - 1.0) / 2.0) * pow(nu / nu_a_2_post, 5.0 / 2.0);
                } else if (nu_a_2_post < nu && nu < nu_cut_post) {
                    // std::cout << "Slow absorbed but thin - post" << std::endl << std::flush;
                    F_nu = Fnu_max_post * pow(nu / nu_m_post, -(p - 1.0) / 2.0);
                } else {
                    F_nu = Fnu_max_post * pow(nu_cut_post / nu_m_post, -(p - 1.0) / 2.0) * pow(nu / nu_cut_post, -p / 2.0);
                }
            }
            // Case 4: nu_a_2_post > nu_cut_post
            else if (nu_a_2_post > nu_cut_post || nu_a_1_post > nu_cut_post) {
                // std::cout << "Case 4 - post" << std::endl << std::flush;
                // Absorption higher than post cutoff
                F_nu = 0.0;
            } else {

                F_nu = 0.0;
            }
        }
        else {
            F_nu = 0.0;
        }

        // Take F_nu back to the rest frame, as we want an emissivity.
        // We use gammas not dopplers here, as equations are defined for
        // the on-axis GRB case
        F_nu /= pow((2*gamma), 3);

        // Convert to CGS emissivity from F_nu making the big assumption that
        // the thin RS occupies the same volume as the jetsimpy forward shock
        emissivity = (F_nu * pow(dist, 2)) / (pow(R, 2) * dR * 1e29);

        return emissivity;
    };

    // Bonus! deep newtonian phase correction
    emissivity_models["sync_dnp"] = [&](const double nu, const Dict& P, const Blast& blast) {
        // std::cout << "dnp called." << std::endl;
        double eps_e = P.at("eps_e");
        double eps_b = P.at("eps_b");
        double p = P.at("p");
        
        double n_blast = blast.n_blast;
        double t = blast.t;
        double gamma = blast.gamma;
        double e = blast.e_density;
    
        double emissivity;
        double gamma_m, gamma_c, B, nu_m, nu_c, e_p;
        
        gamma_m = (p - 2.0) / (p - 1.0) * eps_e * MassP / MassE * (gamma - 1.0);
        double f = 1.0;
        if (gamma_m <= 1) {
            gamma_m = 1.0;
            f = (p - 2.0) / (p - 1.0) * eps_e * MassP / MassE * (gamma - 1.0) / gamma_m;
        }
        B = std::sqrt(8.0 * PI * eps_b * e);
        gamma_c = 6.0 * PI * MassE * gamma * CSpeed / SigmaT / B / B / t;
        nu_m = 3.0 * ECharge * B * gamma_m * gamma_m / 4.0 / PI / CSpeed / MassE;
        nu_c = 3.0 * ECharge * B * gamma_c * gamma_c / 4.0 / PI / CSpeed / MassE;
        e_p = std::sqrt(3.0) * ECharge * ECharge * ECharge * B * f * n_blast / MassE / CSpeed / CSpeed;

        // //////////////////////////////////////
        // // Write timestep data to CSV - new for ref
   
        // static std::ofstream outfile("simulation_data_fs.csv");
        // static bool header_written = false;
        // if (!header_written) {
        //     outfile << "t,gamma,B,nu_m,nu_c\n";
        //     header_written = true;
        // }
        // outfile << t << "," << gamma << "," << B << "," << nu_m << "," << nu_c << "\n";
        // outfile.flush(); // Ensures data is immediately written
        // ////////////////////////////////////////

        if (nu_m < nu_c) {
            if (nu < nu_m) {
                emissivity = e_p * std::cbrt(nu / nu_m);
            }
            else if (nu < nu_c) {
                emissivity = e_p * std::pow(nu / nu_m, - (p - 1) / 2.0);
            }
            else {
                emissivity = e_p * std::pow(nu_c / nu_m, - (p - 1) / 2.0) * std::pow(nu / nu_c, - p / 2);
            }
        }
        else {
            if (nu < nu_c) {
                emissivity = e_p * std::cbrt(nu / nu_c);
            }
            else if (nu < nu_m) {
                emissivity = e_p / std::sqrt(nu / nu_c);
            }
            else {
                emissivity = e_p / std::sqrt(nu_m / nu_c) * std::pow(nu / nu_m, - p / 2);
            }
        }

        return emissivity;
    };

    // ---------- define your own model below ---------- //
    // emissivity_models["model_name"] = [](const double nu, const Dict& P, const Blast& blast) {
    //     ...
    //     return emissivity;
    // }
}

// weighted average models
void Models::registerAvgModels() {
    // for offset
    avg_models["offset"] = [](const double nu, const Dict& P, const Blast& blast) {
        double theta_v = P.at("theta_v");
        double x_tilde = - std::sin(blast.theta) * std::cos(blast.phi) * std::cos(theta_v) + std::cos(blast.theta) * std::sin(theta_v);
        return x_tilde * blast.R;
    };

    // for sigma_x
    avg_models["sigma_x"] = [](const double nu, const Dict& P, const Blast& blast) {
        double theta_v = P.at("theta_v");
        double x_tilde = - std::sin(blast.theta) * std::cos(blast.phi) * std::cos(theta_v) + std::cos(blast.theta) * std::sin(theta_v);
        return x_tilde * blast.R * x_tilde * blast.R;
    };

    // for sigma_y
    avg_models["sigma_y"] = [](const double nu, const Dict& P, const Blast& blast) {
        double y = std::sin(blast.theta) * std::sin(blast.phi);
        return y * blast.R * y * blast.R;
    };

    // ---------- define your own model below ---------- //
    // avg_models["model_name"] = [](const double nu, const Dict& P, const Blast& blast) {
    //     ...
    //     return xxx;
    // }
}