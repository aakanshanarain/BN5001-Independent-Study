#ifdef CHASTE_CVODE
//! @file
#include "TwoHitMechanism2025WithSac.hpp"
#include <cmath>
#include <cfloat>
#include <cassert>
#include <memory>
#include "Exception.hpp"
#include "OdeSystemInformation.hpp"
#include "RegularStimulus.hpp"
#include "HeartConfig.hpp"
#include "IsNan.hpp"
#include "MathsCustomFunctions.hpp"

#if CHASTE_SUNDIALS_VERSION >= 60000
#include "CvodeContextManager.hpp"
#endif





    boost::shared_ptr<RegularStimulus> CellTwoHitMechanism2025WithSacFromCellMLCvode::UseCellMLDefaultStimulus()
    {
        // Use the default stimulus specified by CellML metadata
        const double var_chaste_interface__membrane__stim_amplitude_converted = 52 * HeartConfig::Instance()->GetCapacitance(); // uA_per_cm2
        const double var_chaste_interface__membrane__stim_duration = 1; // millisecond
        const double var_chaste_interface__membrane__stim_period = 1000; // millisecond
        const double var_chaste_interface__membrane__stim_start = 0; // millisecond
        boost::shared_ptr<RegularStimulus> p_cellml_stim(new RegularStimulus(
                -fabs(var_chaste_interface__membrane__stim_amplitude_converted),
                var_chaste_interface__membrane__stim_duration,
                var_chaste_interface__membrane__stim_period,
                var_chaste_interface__membrane__stim_start
                ));
        mpIntracellularStimulus = p_cellml_stim;
        return p_cellml_stim;
    }

    CellTwoHitMechanism2025WithSacFromCellMLCvode::CellTwoHitMechanism2025WithSacFromCellMLCvode(boost::shared_ptr<AbstractIvpOdeSolver> pOdeSolver /* unused; should be empty */, boost::shared_ptr<AbstractStimulusFunction> pIntracellularStimulus)
        : AbstractCvodeCell(
                pOdeSolver,
                19,
                0,
                pIntracellularStimulus)
    {
        // Time units: millisecond
        //
        this->mpSystemInfo = OdeSystemInformation<CellTwoHitMechanism2025WithSacFromCellMLCvode>::Instance();
        Init();

        // We have a default stimulus specified in the CellML file metadata
        this->mHasDefaultStimulusFromCellML = true;
        mUseAnalyticJacobian = true;
        mHasAnalyticJacobian = true;
        
        NV_Ith_S(this->mParameters, 0) = 0.185; // (var_membrane__Cm) [microF]
        
            alpha_iKs = 1.0;
            mPiezoEnabled = false;
            mCurrentTime = 0.0;
        
        mPiezoScaleChronic = 1.0;
        mPiezoLambdaHalf = 0.042;
        mPiezoKLambda = 0.01;
        mPiezoGNa = 0.0007239819004524887;
        mPiezoGK = 0.0006733031674208145;
        mPiezoGCa = 0.00020271493212669687;
        
        mStretch = 1.0;
    }

    CellTwoHitMechanism2025WithSacFromCellMLCvode::~CellTwoHitMechanism2025WithSacFromCellMLCvode()
    {
    }


    void CellTwoHitMechanism2025WithSacFromCellMLCvode::VerifyStateVariables()
    {
        
        const double tol = 100*this->mAbsTol;
        N_Vector rY = rGetStateVariables();
        std::string error_message = "";
        
        for (unsigned i=0; i < 19; i++)
        {
            if(std::isnan(NV_Ith_S(rY, i))){
                error_message += "State variable " + this->rGetStateVariableNames()[i] + " is not a number\n";
            }
            if(std::isinf(NV_Ith_S(rY, i))){
                error_message += "State variable " + this->rGetStateVariableNames()[i] + " has become INFINITE\n";
            }
            if(this->is_concentration[i] && NV_Ith_S(rY, i) < -tol)
            {
                error_message += "Concentration " + this->rGetStateVariableNames()[i] + " below 0\n";
            }
            if(this->is_probability[i] && NV_Ith_S(rY, i) < -tol)
            {
                error_message += "Probability " + this->rGetStateVariableNames()[i] + " below 0\n";
            }
            if(this->is_probability[i] && NV_Ith_S(rY, i) > 1 + tol)
            {
                error_message += "Probability " + this->rGetStateVariableNames()[i] + " above 1\n";
            }
        }
        if (error_message != ""){
            EXCEPTION(DumpState(error_message));
        }
    }

    double CellTwoHitMechanism2025WithSacFromCellMLCvode::GetIIonic(const std::vector<double>* pStateVariables)
    {
        // For state variable interpolation (SVI) we read in interpolated state variables,
        // otherwise for ionic current interpolation (ICI) we use the state variables of this model (node).
        N_Vector rY;
        bool made_new_cvode_vector = false;
        if (!pStateVariables)
        {
            rY = rGetStateVariables();
        }
        else
        {
            made_new_cvode_vector = true;
            rY = MakeNVector(*pStateVariables);
        }
        double var_chaste_interface__membrane__V = (mSetVoltageDerivativeToZero ? this->mFixedVoltage : NV_Ith_S(rY, 0));
        // Units: millivolt; Initial value: -85.23
        double var_chaste_interface__rapid_time_dependent_potassium_current_Xr1_gate__Xr1 = NV_Ith_S(rY, 1);
        // Units: dimensionless; Initial value: 0.00621
        double var_chaste_interface__rapid_time_dependent_potassium_current_Xr2_gate__Xr2 = NV_Ith_S(rY, 2);
        // Units: dimensionless; Initial value: 0.4712
        double var_chaste_interface__slow_time_dependent_potassium_current_Xs_gate__Xs = NV_Ith_S(rY, 3);
        // Units: dimensionless; Initial value: 0.0095
        double var_chaste_interface__fast_sodium_current_m_gate__m = NV_Ith_S(rY, 4);
        // Units: dimensionless; Initial value: 0.00172
        double var_chaste_interface__fast_sodium_current_h_gate__h = NV_Ith_S(rY, 5);
        // Units: dimensionless; Initial value: 0.7444
        double var_chaste_interface__fast_sodium_current_j_gate__j = NV_Ith_S(rY, 6);
        // Units: dimensionless; Initial value: 0.7045
        double var_chaste_interface__L_type_Ca_current_d_gate__d = NV_Ith_S(rY, 7);
        // Units: dimensionless; Initial value: 3.373e-05
        double var_chaste_interface__L_type_Ca_current_f_gate__f = NV_Ith_S(rY, 8);
        // Units: dimensionless; Initial value: 0.7888
        double var_chaste_interface__L_type_Ca_current_f2_gate__f2 = NV_Ith_S(rY, 9);
        // Units: dimensionless; Initial value: 0.9755
        double var_chaste_interface__L_type_Ca_current_fCass_gate__fCass = NV_Ith_S(rY, 10);
        // Units: dimensionless; Initial value: 0.9953
        double var_chaste_interface__transient_outward_current_s_gate__s = NV_Ith_S(rY, 11);
        // Units: dimensionless; Initial value: 0.999998
        double var_chaste_interface__transient_outward_current_r_gate__r = NV_Ith_S(rY, 12);
        // Units: dimensionless; Initial value: 2.42e-08
        double var_chaste_interface__calcium_dynamics__Ca_i = NV_Ith_S(rY, 13);
        // Units: millimolar; Initial value: 0.000126
        double var_chaste_interface__calcium_dynamics__Ca_ss = NV_Ith_S(rY, 15);
        // Units: millimolar; Initial value: 0.00036
        double var_chaste_interface__sodium_dynamics__Na_i = NV_Ith_S(rY, 17);
        // Units: millimolar; Initial value: 8.604
        double var_chaste_interface__potassium_dynamics__K_i = NV_Ith_S(rY, 18);
        // Units: millimolar; Initial value: 136.89
        
        const double var_calcium_background_current__g_bca = 0.00059199999999999997; // nanoS_per_picoF
        const double var_calcium_dynamics__Ca_o = 2; // millimolar
        const double var_calcium_pump_current__K_pCa = 0.00050000000000000001; // millimolar
        const double var_calcium_pump_current__g_pCa = 0.12379999999999999; // picoA_per_picoF
        const double var_calcium_pump_current__i_p_Ca = var_chaste_interface__calcium_dynamics__Ca_i * var_calcium_pump_current__g_pCa / (var_chaste_interface__calcium_dynamics__Ca_i + var_calcium_pump_current__K_pCa); // picoA_per_picoF
        const double var_fast_sodium_current__g_Na = 14.837999999999999; // nanoS_per_picoF
        const double var_inward_rectifier_potassium_current__g_K1 = 5.4050000000000002; // nanoS_per_picoF
        const double var_membrane__F = 96485.341499999995; // coulomb_per_millimole
        const double var_membrane__R = 8314.4719999999998; // joule_per_mole_kelvin
        const double var_membrane__T = 310; // kelvin
        const double var_L_type_Ca_current__i_CaL = (((var_chaste_interface__membrane__V >= 14.999998664311967) && (var_chaste_interface__membrane__V <= 15.000001335688033)) ? (374338.90822798351 * (-14.999998664311967 + var_chaste_interface__membrane__V) * (9.9843031384058957e-7 * (-2 + 0.25 * var_chaste_interface__calcium_dynamics__Ca_ss * exp(9.9999999999858739e-8)) * var_chaste_interface__L_type_Ca_current_d_gate__d * var_chaste_interface__L_type_Ca_current_f2_gate__f2 * var_chaste_interface__L_type_Ca_current_fCass_gate__fCass * var_chaste_interface__L_type_Ca_current_f_gate__f / (-1 + exp(9.9999999999858739e-8)) + 9.9843031384058957e-7 * (-2 + 0.25 * var_chaste_interface__calcium_dynamics__Ca_ss * exp(-9.9999999999858739e-8)) * var_chaste_interface__L_type_Ca_current_d_gate__d * var_chaste_interface__L_type_Ca_current_f2_gate__f2 * var_chaste_interface__L_type_Ca_current_fCass_gate__fCass * var_chaste_interface__L_type_Ca_current_f_gate__f / (-1 + exp(-9.9999999999858739e-8))) - 9.9843031384058957e-7 * (-2 + 0.25 * var_chaste_interface__calcium_dynamics__Ca_ss * exp(-9.9999999999858739e-8)) * var_chaste_interface__L_type_Ca_current_d_gate__d * var_chaste_interface__L_type_Ca_current_f2_gate__f2 * var_chaste_interface__L_type_Ca_current_fCass_gate__fCass * var_chaste_interface__L_type_Ca_current_f_gate__f / (-1 + exp(-9.9999999999858739e-8))) : (0.74750262724961847 * (-2 + 0.25 * var_chaste_interface__calcium_dynamics__Ca_ss * exp(-1.1230167246823641 + 0.074867781645490947 * var_chaste_interface__membrane__V)) * (-15 + var_chaste_interface__membrane__V) * var_chaste_interface__L_type_Ca_current_d_gate__d * var_chaste_interface__L_type_Ca_current_f2_gate__f2 * var_chaste_interface__L_type_Ca_current_fCass_gate__fCass * var_chaste_interface__L_type_Ca_current_f_gate__f / (-1 + exp(-1.1230167246823641 + 0.074867781645490947 * var_chaste_interface__membrane__V)))); // picoA_per_picoF
        const double var_piezo_current__enable_piezo = (mPiezoEnabled ? 1.0 : 0.0); // dimensionless
        const double var_piezo_current__g_Piezo_Ca = mPiezoGCa; // nanoS_per_picoF
        const double var_piezo_current__g_Piezo_K = mPiezoGK; // nanoS_per_picoF
        const double var_piezo_current__g_Piezo_Na = mPiezoGNa; // nanoS_per_picoF
        const double var_piezo_current__k_lambda = mPiezoKLambda; // dimensionless
        const double var_piezo_current__lambda_half = mPiezoLambdaHalf; // dimensionless
        const double var_piezo_current__scale_chronic = mPiezoScaleChronic; // dimensionless
        const double var_potassium_dynamics__K_o = 5.4000000000000004; // millimolar
        const double var_potassium_pump_current__g_pK = 0.0146; // nanoS_per_picoF
        const double var_rapid_time_dependent_potassium_current__g_Kr = 0.22950000000000001; // nanoS_per_picoF
        const double var_reversal_potentials__E_Ca = 0.5 * var_membrane__R * var_membrane__T * log(var_calcium_dynamics__Ca_o / var_chaste_interface__calcium_dynamics__Ca_i) / var_membrane__F; // millivolt
        const double var_calcium_background_current__i_b_Ca = (-var_reversal_potentials__E_Ca + var_chaste_interface__membrane__V) * var_calcium_background_current__g_bca; // picoA_per_picoF
        const double var_reversal_potentials__E_K = var_membrane__R * var_membrane__T * log(var_potassium_dynamics__K_o / var_chaste_interface__potassium_dynamics__K_i) / var_membrane__F; // millivolt
        const double var_inward_rectifier_potassium_current__alpha_K1 = 0.10000000000000001 / (1 + exp(-12 + 0.059999999999999998 * var_chaste_interface__membrane__V - 0.059999999999999998 * var_reversal_potentials__E_K)); // dimensionless
        const double var_inward_rectifier_potassium_current__beta_K1 = (3 * exp(0.02 + 0.00020000000000000001 * var_chaste_interface__membrane__V - 0.00020000000000000001 * var_reversal_potentials__E_K) + exp(-1 + 0.10000000000000001 * var_chaste_interface__membrane__V - 0.10000000000000001 * var_reversal_potentials__E_K)) / (1 + exp(0.5 * var_reversal_potentials__E_K - 0.5 * var_chaste_interface__membrane__V)); // dimensionless
        const double var_inward_rectifier_potassium_current__xK1_inf = var_inward_rectifier_potassium_current__alpha_K1 / (var_inward_rectifier_potassium_current__alpha_K1 + var_inward_rectifier_potassium_current__beta_K1); // dimensionless
        const double var_inward_rectifier_potassium_current__i_K1 = 0.43033148291193518 * sqrt(var_potassium_dynamics__K_o) * (-var_reversal_potentials__E_K + var_chaste_interface__membrane__V) * var_inward_rectifier_potassium_current__g_K1 * var_inward_rectifier_potassium_current__xK1_inf; // picoA_per_picoF
        const double var_potassium_pump_current__i_p_K = (-var_reversal_potentials__E_K + var_chaste_interface__membrane__V) * var_potassium_pump_current__g_pK / (1 + exp(4.1806020066889626 - 0.16722408026755853 * var_chaste_interface__membrane__V)); // picoA_per_picoF
        const double var_rapid_time_dependent_potassium_current__i_Kr = 0.43033148291193518 * sqrt(var_potassium_dynamics__K_o) * (-var_reversal_potentials__E_K + var_chaste_interface__membrane__V) * var_rapid_time_dependent_potassium_current__g_Kr * var_chaste_interface__rapid_time_dependent_potassium_current_Xr1_gate__Xr1 * var_chaste_interface__rapid_time_dependent_potassium_current_Xr2_gate__Xr2; // picoA_per_picoF
        const double var_reversal_potentials__P_kna = 0.029999999999999999; // dimensionless
        const double var_slow_time_dependent_potassium_current__alpha_IKs = alpha_iKs; // dimensionless
        const double var_slow_time_dependent_potassium_current__g_Ks = 0.39200000000000002; // nanoS_per_picoF
        const double var_sodium_background_current__g_bna = 0.00029; // nanoS_per_picoF
        const double var_sodium_calcium_exchanger_current__K_NaCa = 850; // picoA_per_picoF
        const double var_sodium_calcium_exchanger_current__K_sat = 0.10000000000000001; // dimensionless
        const double var_sodium_calcium_exchanger_current__Km_Ca = 1.3799999999999999; // millimolar
        const double var_sodium_calcium_exchanger_current__Km_Nai = 87.5; // millimolar
        const double var_sodium_calcium_exchanger_current__alpha = 2.5; // dimensionless
        const double var_sodium_calcium_exchanger_current__gamma = 0.34999999999999998; // dimensionless
        const double var_sodium_dynamics__Na_o = 140; // millimolar
        const double var_reversal_potentials__E_Ks = var_membrane__R * var_membrane__T * log((var_reversal_potentials__P_kna * var_sodium_dynamics__Na_o + var_potassium_dynamics__K_o) / (var_reversal_potentials__P_kna * var_chaste_interface__sodium_dynamics__Na_i + var_chaste_interface__potassium_dynamics__K_i)) / var_membrane__F; // millivolt
        const double var_reversal_potentials__E_Na = var_membrane__R * var_membrane__T * log(var_sodium_dynamics__Na_o / var_chaste_interface__sodium_dynamics__Na_i) / var_membrane__F; // millivolt
        const double var_fast_sodium_current__i_Na = pow(var_chaste_interface__fast_sodium_current_m_gate__m, 3) * (-var_reversal_potentials__E_Na + var_chaste_interface__membrane__V) * var_fast_sodium_current__g_Na * var_chaste_interface__fast_sodium_current_h_gate__h * var_chaste_interface__fast_sodium_current_j_gate__j; // picoA_per_picoF
        const double var_slow_time_dependent_potassium_current__i_Ks = pow(var_chaste_interface__slow_time_dependent_potassium_current_Xs_gate__Xs, 2) * (-var_reversal_potentials__E_Ks + var_chaste_interface__membrane__V) * var_slow_time_dependent_potassium_current__alpha_IKs * var_slow_time_dependent_potassium_current__g_Ks; // picoA_per_picoF
        const double var_sodium_background_current__i_b_Na = (-var_reversal_potentials__E_Na + var_chaste_interface__membrane__V) * var_sodium_background_current__g_bna; // picoA_per_picoF
        const double var_sodium_calcium_exchanger_current__i_NaCa = (pow(var_chaste_interface__sodium_dynamics__Na_i, 3) * var_calcium_dynamics__Ca_o * exp(var_membrane__F * var_chaste_interface__membrane__V * var_sodium_calcium_exchanger_current__gamma / (var_membrane__R * var_membrane__T)) - pow(var_sodium_dynamics__Na_o, 3) * var_chaste_interface__calcium_dynamics__Ca_i * var_sodium_calcium_exchanger_current__alpha * exp((-1 + var_sodium_calcium_exchanger_current__gamma) * var_membrane__F * var_chaste_interface__membrane__V / (var_membrane__R * var_membrane__T))) * var_sodium_calcium_exchanger_current__K_NaCa / ((1 + var_sodium_calcium_exchanger_current__K_sat * exp((-1 + var_sodium_calcium_exchanger_current__gamma) * var_membrane__F * var_chaste_interface__membrane__V / (var_membrane__R * var_membrane__T))) * (pow(var_sodium_calcium_exchanger_current__Km_Nai, 3) + pow(var_sodium_dynamics__Na_o, 3)) * (var_calcium_dynamics__Ca_o + var_sodium_calcium_exchanger_current__Km_Ca)); // picoA_per_picoF
        const double var_sodium_potassium_pump_current__K_mNa = 40; // millimolar
        const double var_sodium_potassium_pump_current__K_mk = 1; // millimolar
        const double var_sodium_potassium_pump_current__P_NaK = 2.3153999999999999; // picoA_per_picoF
        const double var_sodium_potassium_pump_current__i_NaK = var_potassium_dynamics__K_o * var_chaste_interface__sodium_dynamics__Na_i * var_sodium_potassium_pump_current__P_NaK / ((var_potassium_dynamics__K_o + var_sodium_potassium_pump_current__K_mk) * (var_chaste_interface__sodium_dynamics__Na_i + var_sodium_potassium_pump_current__K_mNa) * (1 + 0.035299999999999998 * exp(-var_membrane__F * var_chaste_interface__membrane__V / (var_membrane__R * var_membrane__T)) + 0.1245 * exp(-0.10000000000000001 * var_membrane__F * var_chaste_interface__membrane__V / (var_membrane__R * var_membrane__T)))); // picoA_per_picoF
        // Use stretch from mechanics solver (set via SetStretch()) for Piezo activation
        const double var_piezo_current__lambda_S = mStretch; // dimensionless
        const double var_piezo_current__eps = -1 + var_piezo_current__lambda_S; // dimensionless
        const double var_piezo_current__A = 1 / (1 + exp((-var_piezo_current__eps + var_piezo_current__lambda_half) / var_piezo_current__k_lambda)); // dimensionless
        const double var_piezo_current__i_Piezo_Ca = (-var_reversal_potentials__E_Ca + var_chaste_interface__membrane__V) * var_piezo_current__A * var_piezo_current__enable_piezo * var_piezo_current__g_Piezo_Ca * var_piezo_current__scale_chronic; // picoA_per_picoF
        const double var_piezo_current__i_Piezo_K = (-var_reversal_potentials__E_K + var_chaste_interface__membrane__V) * var_piezo_current__A * var_piezo_current__enable_piezo * var_piezo_current__g_Piezo_K * var_piezo_current__scale_chronic; // picoA_per_picoF
        const double var_piezo_current__i_Piezo_Na = (-var_reversal_potentials__E_Na + var_chaste_interface__membrane__V) * var_piezo_current__A * var_piezo_current__enable_piezo * var_piezo_current__g_Piezo_Na * var_piezo_current__scale_chronic; // picoA_per_picoF
        const double var_piezo_current__i_Piezo = var_piezo_current__i_Piezo_Ca + var_piezo_current__i_Piezo_K + var_piezo_current__i_Piezo_Na; // picoA_per_picoF
        const double var_transient_outward_current__g_to = 0.29399999999999998; // nanoS_per_picoF
        const double var_transient_outward_current__i_to = (-var_reversal_potentials__E_K + var_chaste_interface__membrane__V) * var_transient_outward_current__g_to * var_chaste_interface__transient_outward_current_r_gate__r * var_chaste_interface__transient_outward_current_s_gate__s; // picoA_per_picoF
        const double var_chaste_interface__i_ionic = (var_L_type_Ca_current__i_CaL + var_calcium_background_current__i_b_Ca + var_calcium_pump_current__i_p_Ca + var_fast_sodium_current__i_Na + var_inward_rectifier_potassium_current__i_K1 + var_piezo_current__i_Piezo + var_potassium_pump_current__i_p_K + var_rapid_time_dependent_potassium_current__i_Kr + var_slow_time_dependent_potassium_current__i_Ks + var_sodium_background_current__i_b_Na + var_sodium_calcium_exchanger_current__i_NaCa + var_sodium_potassium_pump_current__i_NaK + var_transient_outward_current__i_to) * HeartConfig::Instance()->GetCapacitance(); // uA_per_cm2

        const double i_ionic = var_chaste_interface__i_ionic;
        if (made_new_cvode_vector)
        {
            DeleteVector(rY);
        }
        EXCEPT_IF_NOT(!std::isnan(i_ionic));
        return i_ionic;
    }

    void CellTwoHitMechanism2025WithSacFromCellMLCvode::EvaluateYDerivatives(double mCurrentTime, const N_Vector rY, N_Vector rDY)
    {
        mCurrentTime = mCurrentTime;
        // Inputs:
        // Time units: millisecond
        double var_chaste_interface__membrane__V = (mSetVoltageDerivativeToZero ? this->mFixedVoltage : NV_Ith_S(rY, 0));
        // Units: millivolt; Initial value: -85.23
        double var_chaste_interface__rapid_time_dependent_potassium_current_Xr1_gate__Xr1 = NV_Ith_S(rY, 1);
        // Units: dimensionless; Initial value: 0.00621
        double var_chaste_interface__rapid_time_dependent_potassium_current_Xr2_gate__Xr2 = NV_Ith_S(rY, 2);
        // Units: dimensionless; Initial value: 0.4712
        double var_chaste_interface__slow_time_dependent_potassium_current_Xs_gate__Xs = NV_Ith_S(rY, 3);
        // Units: dimensionless; Initial value: 0.0095
        double var_chaste_interface__fast_sodium_current_m_gate__m = NV_Ith_S(rY, 4);
        // Units: dimensionless; Initial value: 0.00172
        double var_chaste_interface__fast_sodium_current_h_gate__h = NV_Ith_S(rY, 5);
        // Units: dimensionless; Initial value: 0.7444
        double var_chaste_interface__fast_sodium_current_j_gate__j = NV_Ith_S(rY, 6);
        // Units: dimensionless; Initial value: 0.7045
        double var_chaste_interface__L_type_Ca_current_d_gate__d = NV_Ith_S(rY, 7);
        // Units: dimensionless; Initial value: 3.373e-05
        double var_chaste_interface__L_type_Ca_current_f_gate__f = NV_Ith_S(rY, 8);
        // Units: dimensionless; Initial value: 0.7888
        double var_chaste_interface__L_type_Ca_current_f2_gate__f2 = NV_Ith_S(rY, 9);
        // Units: dimensionless; Initial value: 0.9755
        double var_chaste_interface__L_type_Ca_current_fCass_gate__fCass = NV_Ith_S(rY, 10);
        // Units: dimensionless; Initial value: 0.9953
        double var_chaste_interface__transient_outward_current_s_gate__s = NV_Ith_S(rY, 11);
        // Units: dimensionless; Initial value: 0.999998
        double var_chaste_interface__transient_outward_current_r_gate__r = NV_Ith_S(rY, 12);
        // Units: dimensionless; Initial value: 2.42e-08
        double var_chaste_interface__calcium_dynamics__Ca_i = NV_Ith_S(rY, 13);
        // Units: millimolar; Initial value: 0.000126
        double var_chaste_interface__calcium_dynamics__Ca_SR = NV_Ith_S(rY, 14);
        // Units: millimolar; Initial value: 3.64
        double var_chaste_interface__calcium_dynamics__Ca_ss = NV_Ith_S(rY, 15);
        // Units: millimolar; Initial value: 0.00036
        double var_chaste_interface__calcium_dynamics__R_prime = NV_Ith_S(rY, 16);
        // Units: dimensionless; Initial value: 0.9073
        double var_chaste_interface__sodium_dynamics__Na_i = NV_Ith_S(rY, 17);
        // Units: millimolar; Initial value: 8.604
        double var_chaste_interface__potassium_dynamics__K_i = NV_Ith_S(rY, 18);
        // Units: millimolar; Initial value: 136.89

        // Mathematics
        double d_dt_chaste_interface_var_membrane__V;
        const double var_calcium_background_current__g_bca = 0.00059199999999999997; // nanoS_per_picoF
        const double var_calcium_dynamics__Buf_c = 0.20000000000000001; // millimolar
        const double var_calcium_dynamics__Buf_sr = 10; // millimolar
        const double var_calcium_dynamics__Buf_ss = 0.40000000000000002; // millimolar
        const double var_calcium_dynamics__Ca_o = 2; // millimolar
        const double var_L_type_Ca_current_fCass_gate__fCass_inf = 0.40000000000000002 + 0.59999999999999998 / (1 + 399.99999999999994 * pow(var_chaste_interface__calcium_dynamics__Ca_ss, 2)); // dimensionless
        const double var_L_type_Ca_current_fCass_gate__tau_fCass = 2 + 80 / (1 + 399.99999999999994 * pow(var_chaste_interface__calcium_dynamics__Ca_ss, 2)); // millisecond
        const double d_dt_chaste_interface_var_L_type_Ca_current_fCass_gate__fCass = (-var_chaste_interface__L_type_Ca_current_fCass_gate__fCass + var_L_type_Ca_current_fCass_gate__fCass_inf) / var_L_type_Ca_current_fCass_gate__tau_fCass; // 1 / millisecond
        const double var_calcium_dynamics__EC = 1.5; // millimolar
        const double var_calcium_dynamics__K_buf_c = 0.001; // millimolar
        const double var_calcium_dynamics__Ca_i_bufc = 1 / (1 + var_calcium_dynamics__Buf_c * var_calcium_dynamics__K_buf_c / pow((var_chaste_interface__calcium_dynamics__Ca_i + var_calcium_dynamics__K_buf_c), 2)); // dimensionless
        const double var_calcium_dynamics__K_buf_sr = 0.29999999999999999; // millimolar
        const double var_calcium_dynamics__Ca_sr_bufsr = 1 / (1 + var_calcium_dynamics__Buf_sr * var_calcium_dynamics__K_buf_sr / pow((var_chaste_interface__calcium_dynamics__Ca_SR + var_calcium_dynamics__K_buf_sr), 2)); // dimensionless
        const double var_calcium_dynamics__K_buf_ss = 0.00025000000000000001; // millimolar
        const double var_calcium_dynamics__Ca_ss_bufss = 1 / (1 + var_calcium_dynamics__Buf_ss * var_calcium_dynamics__K_buf_ss / pow((var_chaste_interface__calcium_dynamics__Ca_ss + var_calcium_dynamics__K_buf_ss), 2)); // dimensionless
        const double var_calcium_dynamics__K_up = 0.00025000000000000001; // millimolar
        const double var_calcium_dynamics__V_leak = 0.00036000000000000002; // per_millisecond
        const double var_calcium_dynamics__V_rel = 0.061199999999999997; // per_millisecond
        const double var_calcium_dynamics__V_sr = 0.0010939999999999999; // micrometre3
        const double var_calcium_dynamics__V_ss = 5.4679999999999998e-5; // micrometre3
        const double var_calcium_dynamics__V_xfer = 0.0038; // per_millisecond
        const double var_calcium_dynamics__Vmax_up = 0.00541875; // millimolar_per_millisecond
        const double var_calcium_dynamics__i_leak = (-var_chaste_interface__calcium_dynamics__Ca_i + var_chaste_interface__calcium_dynamics__Ca_SR) * var_calcium_dynamics__V_leak; // millimolar_per_millisecond
        const double var_calcium_dynamics__i_up = var_calcium_dynamics__Vmax_up / (1 + pow(var_calcium_dynamics__K_up, 2) / pow(var_chaste_interface__calcium_dynamics__Ca_i, 2)); // millimolar_per_millisecond
        const double var_calcium_dynamics__i_xfer = (-var_chaste_interface__calcium_dynamics__Ca_i + var_chaste_interface__calcium_dynamics__Ca_ss) * var_calcium_dynamics__V_xfer; // millimolar_per_millisecond
        const double var_calcium_dynamics__k1_prime = 0.14999999999999999; // per_millimolar2_per_millisecond
        const double var_calcium_dynamics__k2_prime = 0.044999999999999998; // per_millimolar_per_millisecond
        const double var_calcium_dynamics__k3 = 0.059999999999999998; // per_millisecond
        const double var_calcium_dynamics__k4 = 0.0050000000000000001; // per_millisecond
        const double var_calcium_dynamics__max_sr = 2.5; // dimensionless
        const double var_calcium_dynamics__min_sr = 1; // dimensionless
        const double var_calcium_dynamics__kcasr = -(-var_calcium_dynamics__min_sr + var_calcium_dynamics__max_sr) / (1 + pow(var_calcium_dynamics__EC, 2) / pow(var_chaste_interface__calcium_dynamics__Ca_SR, 2)) + var_calcium_dynamics__max_sr; // dimensionless
        const double var_calcium_dynamics__k1 = var_calcium_dynamics__k1_prime / var_calcium_dynamics__kcasr; // per_millimolar2_per_millisecond
        const double var_calcium_dynamics__O = pow(var_chaste_interface__calcium_dynamics__Ca_ss, 2) * var_chaste_interface__calcium_dynamics__R_prime * var_calcium_dynamics__k1 / (pow(var_chaste_interface__calcium_dynamics__Ca_ss, 2) * var_calcium_dynamics__k1 + var_calcium_dynamics__k3); // dimensionless
        const double var_calcium_dynamics__i_rel = (-var_chaste_interface__calcium_dynamics__Ca_ss + var_chaste_interface__calcium_dynamics__Ca_SR) * var_calcium_dynamics__O * var_calcium_dynamics__V_rel; // millimolar_per_millisecond
        const double d_dt_chaste_interface_var_calcium_dynamics__Ca_SR = (-var_calcium_dynamics__i_leak - var_calcium_dynamics__i_rel + var_calcium_dynamics__i_up) * var_calcium_dynamics__Ca_sr_bufsr; // millimolar / millisecond
        const double var_calcium_dynamics__k2 = var_calcium_dynamics__k2_prime * var_calcium_dynamics__kcasr; // per_millimolar_per_millisecond
        const double d_dt_chaste_interface_var_calcium_dynamics__R_prime = (1 - var_chaste_interface__calcium_dynamics__R_prime) * var_calcium_dynamics__k4 - var_chaste_interface__calcium_dynamics__Ca_ss * var_chaste_interface__calcium_dynamics__R_prime * var_calcium_dynamics__k2; // 1 / millisecond
        const double var_calcium_pump_current__K_pCa = 0.00050000000000000001; // millimolar
        const double var_calcium_pump_current__g_pCa = 0.12379999999999999; // picoA_per_picoF
        const double var_calcium_pump_current__i_p_Ca = var_chaste_interface__calcium_dynamics__Ca_i * var_calcium_pump_current__g_pCa / (var_chaste_interface__calcium_dynamics__Ca_i + var_calcium_pump_current__K_pCa); // picoA_per_picoF
        const double var_fast_sodium_current__g_Na = 14.837999999999999; // nanoS_per_picoF
        const double var_inward_rectifier_potassium_current__g_K1 = 5.4050000000000002; // nanoS_per_picoF
        const double var_membrane__F = 96485.341499999995; // coulomb_per_millimole
        const double var_membrane__R = 8314.4719999999998; // joule_per_mole_kelvin
        const double var_membrane__T = 310; // kelvin
        const double var_L_type_Ca_current__i_CaL = (((var_chaste_interface__membrane__V >= 14.999998664311967) && (var_chaste_interface__membrane__V <= 15.000001335688033)) ? (374338.90822798351 * (-14.999998664311967 + var_chaste_interface__membrane__V) * (9.9843031384058957e-7 * (-2 + 0.25 * var_chaste_interface__calcium_dynamics__Ca_ss * exp(9.9999999999858739e-8)) * var_chaste_interface__L_type_Ca_current_d_gate__d * var_chaste_interface__L_type_Ca_current_f2_gate__f2 * var_chaste_interface__L_type_Ca_current_fCass_gate__fCass * var_chaste_interface__L_type_Ca_current_f_gate__f / (-1 + exp(9.9999999999858739e-8)) + 9.9843031384058957e-7 * (-2 + 0.25 * var_chaste_interface__calcium_dynamics__Ca_ss * exp(-9.9999999999858739e-8)) * var_chaste_interface__L_type_Ca_current_d_gate__d * var_chaste_interface__L_type_Ca_current_f2_gate__f2 * var_chaste_interface__L_type_Ca_current_fCass_gate__fCass * var_chaste_interface__L_type_Ca_current_f_gate__f / (-1 + exp(-9.9999999999858739e-8))) - 9.9843031384058957e-7 * (-2 + 0.25 * var_chaste_interface__calcium_dynamics__Ca_ss * exp(-9.9999999999858739e-8)) * var_chaste_interface__L_type_Ca_current_d_gate__d * var_chaste_interface__L_type_Ca_current_f2_gate__f2 * var_chaste_interface__L_type_Ca_current_fCass_gate__fCass * var_chaste_interface__L_type_Ca_current_f_gate__f / (-1 + exp(-9.9999999999858739e-8))) : (0.74750262724961847 * (-2 + 0.25 * var_chaste_interface__calcium_dynamics__Ca_ss * exp(-1.1230167246823641 + 0.074867781645490947 * var_chaste_interface__membrane__V)) * (-15 + var_chaste_interface__membrane__V) * var_chaste_interface__L_type_Ca_current_d_gate__d * var_chaste_interface__L_type_Ca_current_f2_gate__f2 * var_chaste_interface__L_type_Ca_current_fCass_gate__fCass * var_chaste_interface__L_type_Ca_current_f_gate__f / (-1 + exp(-1.1230167246823641 + 0.074867781645490947 * var_chaste_interface__membrane__V)))); // picoA_per_picoF
        const double var_L_type_Ca_current_d_gate__alpha_d = 0.25 + 1.3999999999999999 / (1 + exp(-2.6923076923076925 - 0.076923076923076927 * var_chaste_interface__membrane__V)); // dimensionless
        const double var_L_type_Ca_current_d_gate__beta_d = 1.3999999999999999 / (1 + exp(1 + 0.20000000000000001 * var_chaste_interface__membrane__V)); // dimensionless
        const double var_L_type_Ca_current_d_gate__d_inf = 1 / (1 + exp(-1.0666666666666667 - 0.13333333333333333 * var_chaste_interface__membrane__V)); // dimensionless
        const double var_L_type_Ca_current_d_gate__gamma_d = 1 / (1 + exp(2.5 - 0.050000000000000003 * var_chaste_interface__membrane__V)); // millisecond
        const double var_L_type_Ca_current_d_gate__tau_d = var_L_type_Ca_current_d_gate__alpha_d * var_L_type_Ca_current_d_gate__beta_d + var_L_type_Ca_current_d_gate__gamma_d; // millisecond
        const double d_dt_chaste_interface_var_L_type_Ca_current_d_gate__d = (-var_chaste_interface__L_type_Ca_current_d_gate__d + var_L_type_Ca_current_d_gate__d_inf) / var_L_type_Ca_current_d_gate__tau_d; // 1 / millisecond
        const double var_L_type_Ca_current_f2_gate__f2_inf = 0.33000000000000002 + 0.67000000000000004 / (1 + exp(5 + 0.14285714285714285 * var_chaste_interface__membrane__V)); // dimensionless
        const double var_L_type_Ca_current_f2_gate__tau_f2 = 80 / (1 + exp(3 + 0.10000000000000001 * var_chaste_interface__membrane__V)) + 31 / (1 + exp(2.5 - 0.10000000000000001 * var_chaste_interface__membrane__V)) + 562 * exp(-3.0375000000000001 * pow((1 + 0.037037037037037035 * var_chaste_interface__membrane__V), 2)); // millisecond
        const double d_dt_chaste_interface_var_L_type_Ca_current_f2_gate__f2 = (-var_chaste_interface__L_type_Ca_current_f2_gate__f2 + var_L_type_Ca_current_f2_gate__f2_inf) / var_L_type_Ca_current_f2_gate__tau_f2; // 1 / millisecond
        const double var_L_type_Ca_current_f_gate__f_inf = 1 / (1 + exp(2.8571428571428572 + 0.14285714285714285 * var_chaste_interface__membrane__V)); // dimensionless
        const double var_L_type_Ca_current_f_gate__tau_f = 20 + 200 / (1 + exp(1.3 - 0.10000000000000001 * var_chaste_interface__membrane__V)) + 180 / (1 + exp(3 + 0.10000000000000001 * var_chaste_interface__membrane__V)) + 1102.5 * exp(-3.2400000000000002 * pow((1 + 0.037037037037037035 * var_chaste_interface__membrane__V), 2)); // millisecond
        const double d_dt_chaste_interface_var_L_type_Ca_current_f_gate__f = (-var_chaste_interface__L_type_Ca_current_f_gate__f + var_L_type_Ca_current_f_gate__f_inf) / var_L_type_Ca_current_f_gate__tau_f; // 1 / millisecond
        const double var_fast_sodium_current_h_gate__alpha_h = ((var_chaste_interface__membrane__V < -40) ? (0.057000000000000002 * exp(-11.764705882352942 - 0.14705882352941177 * var_chaste_interface__membrane__V)) : (0)); // per_millisecond
        const double var_fast_sodium_current_h_gate__beta_h = ((var_chaste_interface__membrane__V < -40) ? (310000 * exp(0.34849999999999998 * var_chaste_interface__membrane__V) + 2.7000000000000002 * exp(0.079000000000000001 * var_chaste_interface__membrane__V)) : (5.9230769230769234 / (1 + exp(-0.96036036036036043 - 0.0900900900900901 * var_chaste_interface__membrane__V)))); // per_millisecond
        const double var_fast_sodium_current_h_gate__h_inf = 1 / pow((1 + exp(9.6298788694481825 + 0.13458950201884254 * var_chaste_interface__membrane__V)), 2); // dimensionless
        const double var_fast_sodium_current_h_gate__tau_h = 1 / (var_fast_sodium_current_h_gate__alpha_h + var_fast_sodium_current_h_gate__beta_h); // millisecond
        const double d_dt_chaste_interface_var_fast_sodium_current_h_gate__h = (-var_chaste_interface__fast_sodium_current_h_gate__h + var_fast_sodium_current_h_gate__h_inf) / var_fast_sodium_current_h_gate__tau_h; // 1 / millisecond
        const double var_fast_sodium_current_j_gate__alpha_j = ((var_chaste_interface__membrane__V < -40) ? ((37.780000000000001 + var_chaste_interface__membrane__V) * (-25428 * exp(0.24440000000000001 * var_chaste_interface__membrane__V) - 6.9480000000000002e-6 * exp(-0.043909999999999998 * var_chaste_interface__membrane__V)) / (1 + exp(24.640530000000002 + 0.311 * var_chaste_interface__membrane__V))) : (0)); // per_millisecond
        const double var_fast_sodium_current_j_gate__beta_j = ((var_chaste_interface__membrane__V < -40) ? (0.024240000000000001 * exp(-0.01052 * var_chaste_interface__membrane__V) / (1 + exp(-5.5312920000000005 - 0.13780000000000001 * var_chaste_interface__membrane__V))) : (0.59999999999999998 * exp(0.057000000000000002 * var_chaste_interface__membrane__V) / (1 + exp(-3.2000000000000002 - 0.10000000000000001 * var_chaste_interface__membrane__V)))); // per_millisecond
        const double var_fast_sodium_current_j_gate__j_inf = 1 / pow((1 + exp(9.6298788694481825 + 0.13458950201884254 * var_chaste_interface__membrane__V)), 2); // dimensionless
        const double var_fast_sodium_current_j_gate__tau_j = 1 / (var_fast_sodium_current_j_gate__alpha_j + var_fast_sodium_current_j_gate__beta_j); // millisecond
        const double d_dt_chaste_interface_var_fast_sodium_current_j_gate__j = (-var_chaste_interface__fast_sodium_current_j_gate__j + var_fast_sodium_current_j_gate__j_inf) / var_fast_sodium_current_j_gate__tau_j; // 1 / millisecond
        const double var_fast_sodium_current_m_gate__alpha_m = 1 / (1 + exp(-12 - 0.20000000000000001 * var_chaste_interface__membrane__V)); // dimensionless
        const double var_fast_sodium_current_m_gate__beta_m = 0.10000000000000001 / (1 + exp(7 + 0.20000000000000001 * var_chaste_interface__membrane__V)) + 0.10000000000000001 / (1 + exp(-0.25 + 0.0050000000000000001 * var_chaste_interface__membrane__V)); // dimensionless
        const double var_fast_sodium_current_m_gate__m_inf = 1 / pow((1 + exp(-6.2967884828349945 - 0.11074197120708749 * var_chaste_interface__membrane__V)), 2); // dimensionless
        const double var_fast_sodium_current_m_gate__tau_m = var_fast_sodium_current_m_gate__alpha_m * var_fast_sodium_current_m_gate__beta_m; // millisecond
        const double d_dt_chaste_interface_var_fast_sodium_current_m_gate__m = (-var_chaste_interface__fast_sodium_current_m_gate__m + var_fast_sodium_current_m_gate__m_inf) / var_fast_sodium_current_m_gate__tau_m; // 1 / millisecond
        const double var_membrane__V_c = 0.016403999999999998; // micrometre3
        const double d_dt_chaste_interface_var_calcium_dynamics__Ca_ss = (var_calcium_dynamics__V_sr * var_calcium_dynamics__i_rel / var_calcium_dynamics__V_ss - var_calcium_dynamics__i_xfer * var_membrane__V_c / var_calcium_dynamics__V_ss - 0.5 * var_L_type_Ca_current__i_CaL * NV_Ith_S(mParameters, 0) / (var_calcium_dynamics__V_ss * var_membrane__F)) * var_calcium_dynamics__Ca_ss_bufss; // millimolar / millisecond
        const double var_membrane__i_Stim_converted = GetIntracellularAreaStimulus(mCurrentTime); // uA_per_cm2
        const double var_membrane__i_Stim = var_membrane__i_Stim_converted / HeartConfig::Instance()->GetCapacitance(); // picoA_per_picoF
        const double var_piezo_current__enable_piezo = (mPiezoEnabled ? 1.0 : 0.0); // dimensionless
        const double var_piezo_current__g_Piezo_Ca = mPiezoGCa; // nanoS_per_picoF
        const double var_piezo_current__g_Piezo_K = mPiezoGK; // nanoS_per_picoF
        const double var_piezo_current__g_Piezo_Na = mPiezoGNa; // nanoS_per_picoF
        const double var_piezo_current__k_lambda = mPiezoKLambda; // dimensionless
        const double var_piezo_current__lambda_half = mPiezoLambdaHalf; // dimensionless
        const double var_piezo_current__scale_chronic = mPiezoScaleChronic; // dimensionless
        const double var_potassium_dynamics__K_o = 5.4000000000000004; // millimolar
        const double var_potassium_pump_current__g_pK = 0.0146; // nanoS_per_picoF
        const double var_rapid_time_dependent_potassium_current__g_Kr = 0.22950000000000001; // nanoS_per_picoF
        const double var_rapid_time_dependent_potassium_current_Xr1_gate__alpha_xr1 = 450 / (1 + exp(-4.5 - 0.10000000000000001 * var_chaste_interface__membrane__V)); // dimensionless
        const double var_rapid_time_dependent_potassium_current_Xr1_gate__beta_xr1 = 6 / (1 + exp(2.6086956521739131 + 0.086956521739130432 * var_chaste_interface__membrane__V)); // dimensionless
        const double var_rapid_time_dependent_potassium_current_Xr1_gate__tau_xr1 = var_rapid_time_dependent_potassium_current_Xr1_gate__alpha_xr1 * var_rapid_time_dependent_potassium_current_Xr1_gate__beta_xr1; // millisecond
        const double var_rapid_time_dependent_potassium_current_Xr1_gate__xr1_inf = 1 / (1 + exp(-3.7142857142857144 - 0.14285714285714285 * var_chaste_interface__membrane__V)); // dimensionless
        const double d_dt_chaste_interface_var_rapid_time_dependent_potassium_current_Xr1_gate__Xr1 = (-var_chaste_interface__rapid_time_dependent_potassium_current_Xr1_gate__Xr1 + var_rapid_time_dependent_potassium_current_Xr1_gate__xr1_inf) / var_rapid_time_dependent_potassium_current_Xr1_gate__tau_xr1; // 1 / millisecond
        const double var_rapid_time_dependent_potassium_current_Xr2_gate__alpha_xr2 = 3 / (1 + exp(-3 - 0.050000000000000003 * var_chaste_interface__membrane__V)); // dimensionless
        const double var_rapid_time_dependent_potassium_current_Xr2_gate__beta_xr2 = 1.1200000000000001 / (1 + exp(-3 + 0.050000000000000003 * var_chaste_interface__membrane__V)); // dimensionless
        const double var_rapid_time_dependent_potassium_current_Xr2_gate__tau_xr2 = var_rapid_time_dependent_potassium_current_Xr2_gate__alpha_xr2 * var_rapid_time_dependent_potassium_current_Xr2_gate__beta_xr2; // millisecond
        const double var_rapid_time_dependent_potassium_current_Xr2_gate__xr2_inf = 1 / (1 + exp(3.6666666666666665 + 0.041666666666666664 * var_chaste_interface__membrane__V)); // dimensionless
        const double d_dt_chaste_interface_var_rapid_time_dependent_potassium_current_Xr2_gate__Xr2 = (-var_chaste_interface__rapid_time_dependent_potassium_current_Xr2_gate__Xr2 + var_rapid_time_dependent_potassium_current_Xr2_gate__xr2_inf) / var_rapid_time_dependent_potassium_current_Xr2_gate__tau_xr2; // 1 / millisecond
        const double var_reversal_potentials__E_Ca = 0.5 * var_membrane__R * var_membrane__T * log(var_calcium_dynamics__Ca_o / var_chaste_interface__calcium_dynamics__Ca_i) / var_membrane__F; // millivolt
        const double var_calcium_background_current__i_b_Ca = (-var_reversal_potentials__E_Ca + var_chaste_interface__membrane__V) * var_calcium_background_current__g_bca; // picoA_per_picoF
        const double var_reversal_potentials__E_K = var_membrane__R * var_membrane__T * log(var_potassium_dynamics__K_o / var_chaste_interface__potassium_dynamics__K_i) / var_membrane__F; // millivolt
        const double var_inward_rectifier_potassium_current__alpha_K1 = 0.10000000000000001 / (1 + exp(-12 + 0.059999999999999998 * var_chaste_interface__membrane__V - 0.059999999999999998 * var_reversal_potentials__E_K)); // dimensionless
        const double var_inward_rectifier_potassium_current__beta_K1 = (3 * exp(0.02 + 0.00020000000000000001 * var_chaste_interface__membrane__V - 0.00020000000000000001 * var_reversal_potentials__E_K) + exp(-1 + 0.10000000000000001 * var_chaste_interface__membrane__V - 0.10000000000000001 * var_reversal_potentials__E_K)) / (1 + exp(0.5 * var_reversal_potentials__E_K - 0.5 * var_chaste_interface__membrane__V)); // dimensionless
        const double var_inward_rectifier_potassium_current__xK1_inf = var_inward_rectifier_potassium_current__alpha_K1 / (var_inward_rectifier_potassium_current__alpha_K1 + var_inward_rectifier_potassium_current__beta_K1); // dimensionless
        const double var_inward_rectifier_potassium_current__i_K1 = 0.43033148291193518 * sqrt(var_potassium_dynamics__K_o) * (-var_reversal_potentials__E_K + var_chaste_interface__membrane__V) * var_inward_rectifier_potassium_current__g_K1 * var_inward_rectifier_potassium_current__xK1_inf; // picoA_per_picoF
        const double var_potassium_pump_current__i_p_K = (-var_reversal_potentials__E_K + var_chaste_interface__membrane__V) * var_potassium_pump_current__g_pK / (1 + exp(4.1806020066889626 - 0.16722408026755853 * var_chaste_interface__membrane__V)); // picoA_per_picoF
        const double var_rapid_time_dependent_potassium_current__i_Kr = 0.43033148291193518 * sqrt(var_potassium_dynamics__K_o) * (-var_reversal_potentials__E_K + var_chaste_interface__membrane__V) * var_rapid_time_dependent_potassium_current__g_Kr * var_chaste_interface__rapid_time_dependent_potassium_current_Xr1_gate__Xr1 * var_chaste_interface__rapid_time_dependent_potassium_current_Xr2_gate__Xr2; // picoA_per_picoF
        const double var_reversal_potentials__P_kna = 0.029999999999999999; // dimensionless
        const double var_slow_time_dependent_potassium_current__alpha_IKs = alpha_iKs; // dimensionless
        const double var_slow_time_dependent_potassium_current__g_Ks = 0.39200000000000002; // nanoS_per_picoF
        const double var_slow_time_dependent_potassium_current_Xs_gate__alpha_xs = 1400 / sqrt(1 + exp(0.83333333333333337 - 0.16666666666666666 * var_chaste_interface__membrane__V)); // dimensionless
        const double var_slow_time_dependent_potassium_current_Xs_gate__beta_xs = 1 / (1 + exp(-2.3333333333333335 + 0.066666666666666666 * var_chaste_interface__membrane__V)); // dimensionless
        const double var_slow_time_dependent_potassium_current_Xs_gate__tau_xs = 80 + var_slow_time_dependent_potassium_current_Xs_gate__alpha_xs * var_slow_time_dependent_potassium_current_Xs_gate__beta_xs; // millisecond
        const double var_slow_time_dependent_potassium_current_Xs_gate__xs_inf = 1 / (1 + exp(-0.35714285714285715 - 0.071428571428571425 * var_chaste_interface__membrane__V)); // dimensionless
        const double d_dt_chaste_interface_var_slow_time_dependent_potassium_current_Xs_gate__Xs = (-var_chaste_interface__slow_time_dependent_potassium_current_Xs_gate__Xs + var_slow_time_dependent_potassium_current_Xs_gate__xs_inf) / var_slow_time_dependent_potassium_current_Xs_gate__tau_xs; // 1 / millisecond
        const double var_sodium_background_current__g_bna = 0.00029; // nanoS_per_picoF
        const double var_sodium_calcium_exchanger_current__K_NaCa = 850; // picoA_per_picoF
        const double var_sodium_calcium_exchanger_current__K_sat = 0.10000000000000001; // dimensionless
        const double var_sodium_calcium_exchanger_current__Km_Ca = 1.3799999999999999; // millimolar
        const double var_sodium_calcium_exchanger_current__Km_Nai = 87.5; // millimolar
        const double var_sodium_calcium_exchanger_current__alpha = 2.5; // dimensionless
        const double var_sodium_calcium_exchanger_current__gamma = 0.34999999999999998; // dimensionless
        const double var_sodium_dynamics__Na_o = 140; // millimolar
        const double var_reversal_potentials__E_Ks = var_membrane__R * var_membrane__T * log((var_reversal_potentials__P_kna * var_sodium_dynamics__Na_o + var_potassium_dynamics__K_o) / (var_reversal_potentials__P_kna * var_chaste_interface__sodium_dynamics__Na_i + var_chaste_interface__potassium_dynamics__K_i)) / var_membrane__F; // millivolt
        const double var_reversal_potentials__E_Na = var_membrane__R * var_membrane__T * log(var_sodium_dynamics__Na_o / var_chaste_interface__sodium_dynamics__Na_i) / var_membrane__F; // millivolt
        const double var_fast_sodium_current__i_Na = pow(var_chaste_interface__fast_sodium_current_m_gate__m, 3) * (-var_reversal_potentials__E_Na + var_chaste_interface__membrane__V) * var_fast_sodium_current__g_Na * var_chaste_interface__fast_sodium_current_h_gate__h * var_chaste_interface__fast_sodium_current_j_gate__j; // picoA_per_picoF
        const double var_slow_time_dependent_potassium_current__i_Ks = pow(var_chaste_interface__slow_time_dependent_potassium_current_Xs_gate__Xs, 2) * (-var_reversal_potentials__E_Ks + var_chaste_interface__membrane__V) * var_slow_time_dependent_potassium_current__alpha_IKs * var_slow_time_dependent_potassium_current__g_Ks; // picoA_per_picoF
        const double var_sodium_background_current__i_b_Na = (-var_reversal_potentials__E_Na + var_chaste_interface__membrane__V) * var_sodium_background_current__g_bna; // picoA_per_picoF
        const double var_sodium_calcium_exchanger_current__i_NaCa = (pow(var_chaste_interface__sodium_dynamics__Na_i, 3) * var_calcium_dynamics__Ca_o * exp(var_membrane__F * var_chaste_interface__membrane__V * var_sodium_calcium_exchanger_current__gamma / (var_membrane__R * var_membrane__T)) - pow(var_sodium_dynamics__Na_o, 3) * var_chaste_interface__calcium_dynamics__Ca_i * var_sodium_calcium_exchanger_current__alpha * exp((-1 + var_sodium_calcium_exchanger_current__gamma) * var_membrane__F * var_chaste_interface__membrane__V / (var_membrane__R * var_membrane__T))) * var_sodium_calcium_exchanger_current__K_NaCa / ((1 + var_sodium_calcium_exchanger_current__K_sat * exp((-1 + var_sodium_calcium_exchanger_current__gamma) * var_membrane__F * var_chaste_interface__membrane__V / (var_membrane__R * var_membrane__T))) * (pow(var_sodium_calcium_exchanger_current__Km_Nai, 3) + pow(var_sodium_dynamics__Na_o, 3)) * (var_calcium_dynamics__Ca_o + var_sodium_calcium_exchanger_current__Km_Ca)); // picoA_per_picoF
        const double var_sodium_potassium_pump_current__K_mNa = 40; // millimolar
        const double var_sodium_potassium_pump_current__K_mk = 1; // millimolar
        const double var_sodium_potassium_pump_current__P_NaK = 2.3153999999999999; // picoA_per_picoF
        const double var_sodium_potassium_pump_current__i_NaK = var_potassium_dynamics__K_o * var_chaste_interface__sodium_dynamics__Na_i * var_sodium_potassium_pump_current__P_NaK / ((var_potassium_dynamics__K_o + var_sodium_potassium_pump_current__K_mk) * (var_chaste_interface__sodium_dynamics__Na_i + var_sodium_potassium_pump_current__K_mNa) * (1 + 0.035299999999999998 * exp(-var_membrane__F * var_chaste_interface__membrane__V / (var_membrane__R * var_membrane__T)) + 0.1245 * exp(-0.10000000000000001 * var_membrane__F * var_chaste_interface__membrane__V / (var_membrane__R * var_membrane__T)))); // picoA_per_picoF
        // Use stretch from mechanics solver (set via SetStretch()) for Piezo activation
        const double var_piezo_current__lambda_S = mStretch; // dimensionless
        const double var_piezo_current__eps = -1 + var_piezo_current__lambda_S; // dimensionless
        const double var_piezo_current__A = 1 / (1 + exp((-var_piezo_current__eps + var_piezo_current__lambda_half) / var_piezo_current__k_lambda)); // dimensionless
        const double var_piezo_current__i_Piezo_Ca = (-var_reversal_potentials__E_Ca + var_chaste_interface__membrane__V) * var_piezo_current__A * var_piezo_current__enable_piezo * var_piezo_current__g_Piezo_Ca * var_piezo_current__scale_chronic; // picoA_per_picoF
        const double d_dt_chaste_interface_var_calcium_dynamics__Ca_i = ((-var_calcium_dynamics__i_up + var_calcium_dynamics__i_leak) * var_calcium_dynamics__V_sr / var_membrane__V_c - 0.5 * (-2 * var_sodium_calcium_exchanger_current__i_NaCa + var_calcium_background_current__i_b_Ca + var_calcium_pump_current__i_p_Ca + var_piezo_current__i_Piezo_Ca) * NV_Ith_S(mParameters, 0) / (var_membrane__F * var_membrane__V_c) + var_calcium_dynamics__i_xfer) * var_calcium_dynamics__Ca_i_bufc; // millimolar / millisecond
        const double var_piezo_current__i_Piezo_K = (-var_reversal_potentials__E_K + var_chaste_interface__membrane__V) * var_piezo_current__A * var_piezo_current__enable_piezo * var_piezo_current__g_Piezo_K * var_piezo_current__scale_chronic; // picoA_per_picoF
        const double var_piezo_current__i_Piezo_Na = (-var_reversal_potentials__E_Na + var_chaste_interface__membrane__V) * var_piezo_current__A * var_piezo_current__enable_piezo * var_piezo_current__g_Piezo_Na * var_piezo_current__scale_chronic; // picoA_per_picoF
        const double d_dt_chaste_interface_var_sodium_dynamics__Na_i = -(3 * var_sodium_calcium_exchanger_current__i_NaCa + 3 * var_sodium_potassium_pump_current__i_NaK + var_fast_sodium_current__i_Na + var_piezo_current__i_Piezo_Na + var_sodium_background_current__i_b_Na) * NV_Ith_S(mParameters, 0) / (var_membrane__F * var_membrane__V_c); // millimolar / millisecond
        const double var_transient_outward_current__g_to = 0.29399999999999998; // nanoS_per_picoF
        const double var_transient_outward_current_r_gate__r_inf = 1 / (1 + exp(3.3333333333333335 - 0.16666666666666666 * var_chaste_interface__membrane__V)); // dimensionless
        const double var_transient_outward_current_r_gate__tau_r = 0.80000000000000004 + 9.5 * exp(-0.88888888888888884 * pow((1 + 0.025000000000000001 * var_chaste_interface__membrane__V), 2)); // millisecond
        const double d_dt_chaste_interface_var_transient_outward_current_r_gate__r = (-var_chaste_interface__transient_outward_current_r_gate__r + var_transient_outward_current_r_gate__r_inf) / var_transient_outward_current_r_gate__tau_r; // 1 / millisecond
        const double var_transient_outward_current__i_to = (-var_reversal_potentials__E_K + var_chaste_interface__membrane__V) * var_transient_outward_current__g_to * var_chaste_interface__transient_outward_current_r_gate__r * var_chaste_interface__transient_outward_current_s_gate__s; // picoA_per_picoF
        const double d_dt_chaste_interface_var_potassium_dynamics__K_i = -(-2 * var_sodium_potassium_pump_current__i_NaK + var_inward_rectifier_potassium_current__i_K1 + var_membrane__i_Stim + var_piezo_current__i_Piezo_K + var_potassium_pump_current__i_p_K + var_rapid_time_dependent_potassium_current__i_Kr + var_slow_time_dependent_potassium_current__i_Ks + var_transient_outward_current__i_to) * NV_Ith_S(mParameters, 0) / (var_membrane__F * var_membrane__V_c); // millimolar / millisecond
        const double var_transient_outward_current_s_gate__s_inf = 1 / (1 + exp(4 + 0.20000000000000001 * var_chaste_interface__membrane__V)); // dimensionless
        const double var_transient_outward_current_s_gate__tau_s = 3 + 5 / (1 + exp(-4 + 0.20000000000000001 * var_chaste_interface__membrane__V)) + 85 * exp(-6.328125 * pow((1 + 0.022222222222222223 * var_chaste_interface__membrane__V), 2)); // millisecond
        const double d_dt_chaste_interface_var_transient_outward_current_s_gate__s = (-var_chaste_interface__transient_outward_current_s_gate__s + var_transient_outward_current_s_gate__s_inf) / var_transient_outward_current_s_gate__tau_s; // 1 / millisecond

        if (mSetVoltageDerivativeToZero)
        {
            d_dt_chaste_interface_var_membrane__V = 0.0;
        }
        else
        {
            const double var_piezo_current__i_Piezo = var_piezo_current__i_Piezo_Ca + var_piezo_current__i_Piezo_K + var_piezo_current__i_Piezo_Na; // picoA_per_picoF
            d_dt_chaste_interface_var_membrane__V = -var_L_type_Ca_current__i_CaL - var_calcium_background_current__i_b_Ca - var_calcium_pump_current__i_p_Ca - var_fast_sodium_current__i_Na - var_inward_rectifier_potassium_current__i_K1 - var_membrane__i_Stim - var_piezo_current__i_Piezo - var_potassium_pump_current__i_p_K - var_rapid_time_dependent_potassium_current__i_Kr - var_slow_time_dependent_potassium_current__i_Ks - var_sodium_background_current__i_b_Na - var_sodium_calcium_exchanger_current__i_NaCa - var_sodium_potassium_pump_current__i_NaK - var_transient_outward_current__i_to; // millivolt / millisecond
        }
        
        NV_Ith_S(rDY,0) = d_dt_chaste_interface_var_membrane__V;
        NV_Ith_S(rDY,1) = d_dt_chaste_interface_var_rapid_time_dependent_potassium_current_Xr1_gate__Xr1;
        NV_Ith_S(rDY,2) = d_dt_chaste_interface_var_rapid_time_dependent_potassium_current_Xr2_gate__Xr2;
        NV_Ith_S(rDY,3) = d_dt_chaste_interface_var_slow_time_dependent_potassium_current_Xs_gate__Xs;
        NV_Ith_S(rDY,4) = d_dt_chaste_interface_var_fast_sodium_current_m_gate__m;
        NV_Ith_S(rDY,5) = d_dt_chaste_interface_var_fast_sodium_current_h_gate__h;
        NV_Ith_S(rDY,6) = d_dt_chaste_interface_var_fast_sodium_current_j_gate__j;
        NV_Ith_S(rDY,7) = d_dt_chaste_interface_var_L_type_Ca_current_d_gate__d;
        NV_Ith_S(rDY,8) = d_dt_chaste_interface_var_L_type_Ca_current_f_gate__f;
        NV_Ith_S(rDY,9) = d_dt_chaste_interface_var_L_type_Ca_current_f2_gate__f2;
        NV_Ith_S(rDY,10) = d_dt_chaste_interface_var_L_type_Ca_current_fCass_gate__fCass;
        NV_Ith_S(rDY,11) = d_dt_chaste_interface_var_transient_outward_current_s_gate__s;
        NV_Ith_S(rDY,12) = d_dt_chaste_interface_var_transient_outward_current_r_gate__r;
        NV_Ith_S(rDY,13) = d_dt_chaste_interface_var_calcium_dynamics__Ca_i;
        NV_Ith_S(rDY,14) = d_dt_chaste_interface_var_calcium_dynamics__Ca_SR;
        NV_Ith_S(rDY,15) = d_dt_chaste_interface_var_calcium_dynamics__Ca_ss;
        NV_Ith_S(rDY,16) = d_dt_chaste_interface_var_calcium_dynamics__R_prime;
        NV_Ith_S(rDY,17) = d_dt_chaste_interface_var_sodium_dynamics__Na_i;
        NV_Ith_S(rDY,18) = d_dt_chaste_interface_var_potassium_dynamics__K_i;
    }

    void CellTwoHitMechanism2025WithSacFromCellMLCvode::EvaluateAnalyticJacobian(double mCurrentTime, N_Vector rY, N_Vector rDY, CHASTE_CVODE_DENSE_MATRIX rJacobian, N_Vector rTmp1, N_Vector rTmp2, N_Vector rTmp3)
    {
        double var_chaste_interface__membrane__V = (mSetVoltageDerivativeToZero ? this->mFixedVoltage : NV_Ith_S(rY, 0));
        // Units: millivolt; Initial value: -85.23
        double var_chaste_interface__rapid_time_dependent_potassium_current_Xr1_gate__Xr1 = NV_Ith_S(rY, 1);
        // Units: dimensionless; Initial value: 0.00621
        double var_chaste_interface__rapid_time_dependent_potassium_current_Xr2_gate__Xr2 = NV_Ith_S(rY, 2);
        // Units: dimensionless; Initial value: 0.4712
        double var_chaste_interface__slow_time_dependent_potassium_current_Xs_gate__Xs = NV_Ith_S(rY, 3);
        // Units: dimensionless; Initial value: 0.0095
        double var_chaste_interface__fast_sodium_current_m_gate__m = NV_Ith_S(rY, 4);
        // Units: dimensionless; Initial value: 0.00172
        double var_chaste_interface__fast_sodium_current_h_gate__h = NV_Ith_S(rY, 5);
        // Units: dimensionless; Initial value: 0.7444
        double var_chaste_interface__fast_sodium_current_j_gate__j = NV_Ith_S(rY, 6);
        // Units: dimensionless; Initial value: 0.7045
        double var_chaste_interface__L_type_Ca_current_d_gate__d = NV_Ith_S(rY, 7);
        // Units: dimensionless; Initial value: 3.373e-05
        double var_chaste_interface__L_type_Ca_current_f_gate__f = NV_Ith_S(rY, 8);
        // Units: dimensionless; Initial value: 0.7888
        double var_chaste_interface__L_type_Ca_current_f2_gate__f2 = NV_Ith_S(rY, 9);
        // Units: dimensionless; Initial value: 0.9755
        double var_chaste_interface__L_type_Ca_current_fCass_gate__fCass = NV_Ith_S(rY, 10);
        // Units: dimensionless; Initial value: 0.9953
        double var_chaste_interface__transient_outward_current_s_gate__s = NV_Ith_S(rY, 11);
        // Units: dimensionless; Initial value: 0.999998
        double var_chaste_interface__transient_outward_current_r_gate__r = NV_Ith_S(rY, 12);
        // Units: dimensionless; Initial value: 2.42e-08
        double var_chaste_interface__calcium_dynamics__Ca_i = NV_Ith_S(rY, 13);
        // Units: millimolar; Initial value: 0.000126
        double var_chaste_interface__calcium_dynamics__Ca_SR = NV_Ith_S(rY, 14);
        // Units: millimolar; Initial value: 3.64
        double var_chaste_interface__calcium_dynamics__Ca_ss = NV_Ith_S(rY, 15);
        // Units: millimolar; Initial value: 0.00036
        double var_chaste_interface__calcium_dynamics__R_prime = NV_Ith_S(rY, 16);
        // Units: dimensionless; Initial value: 0.9073
        double var_chaste_interface__sodium_dynamics__Na_i = NV_Ith_S(rY, 17);
        // Units: millimolar; Initial value: 8.604
        double var_chaste_interface__potassium_dynamics__K_i = NV_Ith_S(rY, 18);
        // Units: millimolar; Initial value: 136.89
        const double var_x0 = exp(9.9999999999858739e-8);
        const double var_x1 = 1 / (-1 + var_x0);
        const double var_x2 = 0.25 * var_chaste_interface__calcium_dynamics__Ca_ss;
        const double var_x3 = var_x1 * (-2 + var_x0 * var_x2);
        const double var_x4 = var_chaste_interface__L_type_Ca_current_f2_gate__f2 * var_chaste_interface__L_type_Ca_current_fCass_gate__fCass;
        const double var_x5 = var_chaste_interface__L_type_Ca_current_d_gate__d * var_chaste_interface__L_type_Ca_current_f_gate__f;
        const double var_x6 = var_x4 * var_x5;
        const double var_x7 = 0.37375131362480923 * var_x6;
        const double var_x8 = exp(-9.9999999999858739e-8);
        const double var_x9 = 1 / (-1 + var_x8);
        const double var_x10 = var_x9 * (-2 + var_x2 * var_x8);
        const double var_x11 = (var_chaste_interface__membrane__V >= 14.999998664311967) && (var_chaste_interface__membrane__V <= 15.000001335688033);
        const double var_x12 = exp(-1.1230167246823641 + 0.074867781645490947 * var_chaste_interface__membrane__V);
        const double var_x13 = -1 + var_x12;
        const double var_x14 = 1 / var_x13;
        const double var_x15 = var_x14 * var_x6;
        const double var_x16 = -2 + var_x12 * var_x2;
        const double var_x17 = 0.74750262724961847 * var_x16;
        const double var_x18 = var_x15 * var_x17;
        const double var_x19 = -15 + var_chaste_interface__membrane__V;
        const double var_x20 = var_x12 * var_x19;
        const double var_x21 = var_x15 * var_x20;
        const double var_x22 = ((var_x11) ? (var_x10 * var_x7 + var_x3 * var_x7) : (var_x18 + 0.013990965869088811 * var_x21 * var_chaste_interface__calcium_dynamics__Ca_ss - 0.055963863476355243 * var_x16 * var_x20 * var_x6 / pow(var_x13, 2)));
        const double var_x23 = exp(4.1806020066889626 - 0.16722408026755853 * var_chaste_interface__membrane__V);
        const double var_x24 = 1 + var_x23;
        const double var_x25 = 1 / var_x24;
        const double var_x26 = pow(var_chaste_interface__slow_time_dependent_potassium_current_Xs_gate__Xs, 2);
        const double var_x27 = var_chaste_interface__transient_outward_current_r_gate__r * var_chaste_interface__transient_outward_current_s_gate__s;
        const double var_x28 = exp(-0.024332029034784559 * var_chaste_interface__membrane__V);
        const double var_x29 = 1 + 0.10000000000000001 * var_x28;
        const double var_x30 = 1 / var_x29;
        const double var_x31 = var_x28 * var_chaste_interface__calcium_dynamics__Ca_i;
        const double var_x32 = pow(var_chaste_interface__sodium_dynamics__Na_i, 3);
        const double var_x33 = exp(0.013101861787960915 * var_chaste_interface__membrane__V);
        const double var_x34 = var_x30 * (166917.71917862206 * var_x31 + 0.026203723575921829 * var_x32 * var_x33);
        const double var_x35 = 1 / var_chaste_interface__potassium_dynamics__K_i;
        const double var_x36 = log(5.4000000000000004 * var_x35);
        const double var_x37 = exp(-12 + 0.059999999999999998 * var_chaste_interface__membrane__V - 1.6028256395817388 * var_x36);
        const double var_x38 = 1 + var_x37;
        const double var_x39 = 1 / var_x38;
        const double var_x40 = exp(13.356880329847826 * var_x36 - 0.5 * var_chaste_interface__membrane__V);
        const double var_x41 = 1 + var_x40;
        const double var_x42 = 1 / var_x41;
        const double var_x43 = exp(0.02 + 0.00020000000000000001 * var_chaste_interface__membrane__V - 0.0053427521319391299 * var_x36);
        const double var_x44 = 0.10000000000000001 * var_chaste_interface__membrane__V;
        const double var_x45 = exp(-1 + var_x44 - 2.6713760659695653 * var_x36);
        const double var_x46 = var_x45 + 3 * var_x43;
        const double var_x47 = 0.10000000000000001 * var_x39 + var_x42 * var_x46;
        const double var_x48 = 1 / var_x47;
        const double var_x49 = var_x39 * var_x48;
        const double var_x50 = var_chaste_interface__rapid_time_dependent_potassium_current_Xr1_gate__Xr1 * var_chaste_interface__rapid_time_dependent_potassium_current_Xr2_gate__Xr2;
        const double var_x51 = var_chaste_interface__fast_sodium_current_h_gate__h * var_chaste_interface__fast_sodium_current_j_gate__j;
        const double var_x52 = pow(var_chaste_interface__fast_sodium_current_m_gate__m, 3);
        const double var_x53 = 14.837999999999999 * var_x52;
        const double var_x54 = -26.713760659695652 * var_x36 + var_chaste_interface__membrane__V;
        const double var_x55 = var_x23 * var_x54 / pow(var_x24, 2);
        const double var_x56 = -6860000 * var_x31 + 2 * var_x32 * var_x33;
        const double var_x57 = var_x28 * var_x56 / pow(var_x29, 2);
        const double var_x58 = 1 / (40 + var_chaste_interface__sodium_dynamics__Na_i);
        const double var_x59 = exp(-0.037433890822745473 * var_chaste_interface__membrane__V);
        const double var_x60 = exp(-0.0037433890822745472 * var_chaste_interface__membrane__V);
        const double var_x61 = 1 + 0.035299999999999998 * var_x59 + 0.1245 * var_x60;
        const double var_x62 = pow(var_x61, (-2));
        const double var_x63 = 0.001321416346042915 * var_x59 + 0.00046605194074318115 * var_x60;
        const double var_x64 = var_x58 * var_x62 * var_x63 * var_chaste_interface__sodium_dynamics__Na_i;
        const double var_x65 = pow(var_x38, (-2));
        const double var_x66 = var_x40 * var_x46 / pow(var_x41, 2);
        const double var_x67 = -0.5 * var_x66 - var_x42 * (0.10000000000000001 * var_x45 + 0.00060000000000000006 * var_x43) + 0.0060000000000000001 * var_x37 * var_x65;
        const double var_x68 = var_x39 * var_x54 / pow(var_x47, 2);
        const double var_x69 = 0.54050000000000009 * var_x68;
        const double var_x70 = 0.22950000000000001 * var_chaste_interface__membrane__V - 6.1308080714001516 * var_x36;
        const double var_x71 = -var_x70;
        const double var_x72 = 0.029999999999999999 * var_chaste_interface__sodium_dynamics__Na_i + var_chaste_interface__potassium_dynamics__K_i;
        const double var_x73 = (-26.713760659695652 * log(9.5999999999999996 / var_x72) + var_chaste_interface__membrane__V) * var_chaste_interface__slow_time_dependent_potassium_current_Xs_gate__Xs;
        const double var_x74 = 1 / var_chaste_interface__sodium_dynamics__Na_i;
        const double var_x75 = -26.713760659695652 * log(140 * var_x74) + var_chaste_interface__membrane__V;
        const double var_x76 = var_x51 * var_x75 * pow(var_chaste_interface__fast_sodium_current_m_gate__m, 2);
        const double var_x77 = var_x53 * var_x75;
        const double var_x78 = -5615083.1234197523 + 374338.90822798351 * var_chaste_interface__membrane__V;
        const double var_x79 = 9.9843031384058957e-7 * var_x4;
        const double var_x80 = var_x79 * var_chaste_interface__L_type_Ca_current_f_gate__f;
        const double var_x81 = var_x3 * var_x80;
        const double var_x82 = var_x10 * var_x80;
        const double var_x83 = var_x14 * var_x17 * var_x19;
        const double var_x84 = var_x4 * var_x83;
        const double var_x85 = ((var_x11) ? (-var_x82 + var_x78 * (var_x81 + var_x82)) : (var_x84 * var_chaste_interface__L_type_Ca_current_f_gate__f));
        const double var_x86 = var_x79 * var_chaste_interface__L_type_Ca_current_d_gate__d;
        const double var_x87 = var_x10 * var_x86;
        const double var_x88 = ((var_x11) ? (-var_x87 + var_x78 * (var_x87 + var_x3 * var_x86)) : (var_x84 * var_chaste_interface__L_type_Ca_current_d_gate__d));
        const double var_x89 = 9.9843031384058957e-7 * var_x5;
        const double var_x90 = var_x89 * var_chaste_interface__L_type_Ca_current_fCass_gate__fCass;
        const double var_x91 = var_x10 * var_x90;
        const double var_x92 = var_x5 * var_x83;
        const double var_x93 = ((var_x11) ? (-var_x91 + var_x78 * (var_x91 + var_x3 * var_x90)) : (var_x92 * var_chaste_interface__L_type_Ca_current_fCass_gate__fCass));
        const double var_x94 = var_x89 * var_chaste_interface__L_type_Ca_current_f2_gate__f2;
        const double var_x95 = var_x10 * var_x94;
        const double var_x96 = ((var_x11) ? (-var_x95 + var_x78 * (var_x95 + var_x3 * var_x94)) : (var_x92 * var_chaste_interface__L_type_Ca_current_f2_gate__f2));
        const double var_x97 = 0.29399999999999998 * var_chaste_interface__membrane__V - 7.8538456339505203 * var_x36;
        const double var_x98 = -var_x97;
        const double var_x99 = 0.00050000000000000001 + var_chaste_interface__calcium_dynamics__Ca_i;
        const double var_x100 = 1 / var_x99;
        const double var_x101 = 0.12379999999999999 * var_x100;
        const double var_x102 = 1 / var_chaste_interface__calcium_dynamics__Ca_i;
        const double var_x103 = pow(var_x99, (-2));
        const double var_x104 = var_x28 * var_x30;
        const double var_x105 = 2.4960757846014739e-7 * var_x6;
        const double var_x106 = var_x105 * var_x8 * var_x9;
        const double var_x107 = ((var_x11) ? (-var_x106 + var_x78 * (var_x106 + var_x0 * var_x1 * var_x105)) : (0.18687565681240462 * var_x21));
        const double var_x108 = 1 / var_x61;
        const double var_x109 = var_x108 * var_x58;
        const double var_x110 = var_x30 * var_x33 * pow(var_chaste_interface__sodium_dynamics__Na_i, 2);
        const double var_x111 = var_x26 * (0.0031249999999999997 * var_chaste_interface__sodium_dynamics__Na_i + 0.10416666666666667 * var_chaste_interface__potassium_dynamics__K_i) / pow(var_x72, 2);
        const double var_x112 = pow((1 + 0.025000000000000001 * var_chaste_interface__sodium_dynamics__Na_i), (-2));
        const double var_x113 = var_x51 * var_x52;
        const double var_x114 = var_x113 * var_x74;
        const double var_x115 = var_x25 * var_x35;
        const double var_x116 = var_x35 * var_x49;
        const double var_x117 = var_x27 * var_x35;
        const double var_x118 = var_x35 * var_x50;
        const double var_x119 = -var_x42 * (2.6713760659695653 * var_x35 * var_x45 + 0.01602825639581739 * var_x35 * var_x43) - 13.356880329847826 * var_x35 * var_x66 + 0.16028256395817389 * var_x35 * var_x37 * var_x65;
        const double var_x120 = 0.10000000000000001 * var_chaste_interface__membrane__V;
        const double var_x121 = exp(-4.5 - var_x120);
        const double var_x122 = 1 + var_x121;
        const double var_x123 = 0.14285714285714285 * var_chaste_interface__membrane__V;
        const double var_x124 = exp(-3.7142857142857144 - var_x123);
        const double var_x125 = 1 + var_x124;
        const double var_x126 = -var_chaste_interface__rapid_time_dependent_potassium_current_Xr1_gate__Xr1 + 1 / var_x125;
        const double var_x127 = exp(2.6086956521739131 + 0.086956521739130432 * var_chaste_interface__membrane__V);
        const double var_x128 = 0.00037037037037037035 + 0.00037037037037037035 * var_x127;
        const double var_x129 = var_x122 * var_x128;
        const double var_x130 = 0.050000000000000003 * var_chaste_interface__membrane__V;
        const double var_x131 = exp(-3 + var_x130);
        const double var_x132 = 0.29761904761904762 + 0.29761904761904762 * var_x131;
        const double var_x133 = exp(3.6666666666666665 + 0.041666666666666664 * var_chaste_interface__membrane__V);
        const double var_x134 = 1 + var_x133;
        const double var_x135 = -var_chaste_interface__rapid_time_dependent_potassium_current_Xr2_gate__Xr2 + 1 / var_x134;
        const double var_x136 = exp(-3 - var_x130);
        const double var_x137 = 1 + var_x136;
        const double var_x138 = var_x132 * var_x137;
        const double var_x139 = 0.16666666666666666 * var_chaste_interface__membrane__V;
        const double var_x140 = exp(0.83333333333333337 - var_x139);
        const double var_x141 = 1 + var_x140;
        const double var_x142 = 1 / sqrt(var_x141);
        const double var_x143 = exp(-2.3333333333333335 + 0.066666666666666666 * var_chaste_interface__membrane__V);
        const double var_x144 = 1 + var_x143;
        const double var_x145 = 1 / var_x144;
        const double var_x146 = var_x142 * var_x145;
        const double var_x147 = exp(-0.35714285714285715 - 0.071428571428571425 * var_chaste_interface__membrane__V);
        const double var_x148 = 1 + var_x147;
        const double var_x149 = 1 / (80 + 1400 * var_x146);
        const double var_x150 = 0.20000000000000001 * var_chaste_interface__membrane__V;
        const double var_x151 = exp(7 + var_x150);
        const double var_x152 = 1 + var_x151;
        const double var_x153 = 1 / var_x152;
        const double var_x154 = exp(-0.25 + 0.0050000000000000001 * var_chaste_interface__membrane__V);
        const double var_x155 = 1 + var_x154;
        const double var_x156 = 1 / var_x155;
        const double var_x157 = 1 / (0.10000000000000001 * var_x153 + 0.10000000000000001 * var_x156);
        const double var_x158 = exp(-6.2967884828349945 - 0.11074197120708749 * var_chaste_interface__membrane__V);
        const double var_x159 = 1 + var_x158;
        const double var_x160 = -var_chaste_interface__fast_sodium_current_m_gate__m + 1 / pow(var_x159, 2);
        const double var_x161 = exp(-12 - var_x150);
        const double var_x162 = 1 + var_x161;
        const double var_x163 = var_x157 * var_x162;
        const double var_x164 = exp(9.6298788694481825 + 0.13458950201884254 * var_chaste_interface__membrane__V);
        const double var_x165 = 1 + var_x164;
        const double var_x166 = -1 / pow(var_x165, 2);
        const double var_x167 = exp(-11.764705882352942 - 0.14705882352941177 * var_chaste_interface__membrane__V);
        const double var_x168 = var_chaste_interface__membrane__V < -40;
        const double var_x169 = exp(0.34849999999999998 * var_chaste_interface__membrane__V);
        const double var_x170 = exp(0.079000000000000001 * var_chaste_interface__membrane__V);
        const double var_x171 = exp(-0.96036036036036043 - 0.0900900900900901 * var_chaste_interface__membrane__V);
        const double var_x172 = 1 + var_x171;
        const double var_x173 = ((var_x168) ? (0.057000000000000002 * var_x167) : (0)) + ((var_x168) ? (310000 * var_x169 + 2.7000000000000002 * var_x170) : (5.9230769230769234 / var_x172));
        const double var_x174 = 0.26917900403768508 * var_x164 / pow(var_x165, 3);
        const double var_x175 = exp(-5.5312920000000005 - 0.13780000000000001 * var_chaste_interface__membrane__V);
        const double var_x176 = 1 + var_x175;
        const double var_x177 = exp(-0.01052 * var_chaste_interface__membrane__V);
        const double var_x178 = var_x177 / var_x176;
        const double var_x179 = exp(-3.2000000000000002 - var_x44);
        const double var_x180 = 1 + var_x179;
        const double var_x181 = exp(0.057000000000000002 * var_chaste_interface__membrane__V);
        const double var_x182 = var_x181 / var_x180;
        const double var_x183 = exp(0.24440000000000001 * var_chaste_interface__membrane__V);
        const double var_x184 = exp(-0.043909999999999998 * var_chaste_interface__membrane__V);
        const double var_x185 = -25428 * var_x183 - 6.9480000000000002e-6 * var_x184;
        const double var_x186 = exp(24.640530000000002 + 0.311 * var_chaste_interface__membrane__V);
        const double var_x187 = 1 + var_x186;
        const double var_x188 = 1 / var_x187;
        const double var_x189 = var_x185 * var_x188;
        const double var_x190 = 37.780000000000001 + var_chaste_interface__membrane__V;
        const double var_x191 = ((var_x168) ? (0.024240000000000001 * var_x178) : (0.59999999999999998 * var_x182)) + ((var_x168) ? (var_x189 * var_x190) : (0));
        const double var_x192 = exp(2.5 - var_x130);
        const double var_x193 = 1 + var_x192;
        const double var_x194 = 1 / var_x193;
        const double var_x195 = exp(1 + var_x150);
        const double var_x196 = 1 + var_x195;
        const double var_x197 = 1 / var_x196;
        const double var_x198 = exp(-2.6923076923076925 - 0.076923076923076927 * var_chaste_interface__membrane__V);
        const double var_x199 = 1 + var_x198;
        const double var_x200 = 0.25 + 1.3999999999999999 / var_x199;
        const double var_x201 = var_x197 * var_x200;
        const double var_x202 = exp(-1.0666666666666667 - 0.13333333333333333 * var_chaste_interface__membrane__V);
        const double var_x203 = 1 + var_x202;
        const double var_x204 = 1 / (var_x194 + 1.3999999999999999 * var_x201);
        const double var_x205 = exp(3 + var_x120);
        const double var_x206 = 1 + var_x205;
        const double var_x207 = 1 / var_x206;
        const double var_x208 = exp(1.3 - var_x120);
        const double var_x209 = 1 + var_x208;
        const double var_x210 = 1 / var_x209;
        const double var_x211 = pow((1 + 0.037037037037037035 * var_chaste_interface__membrane__V), 2);
        const double var_x212 = exp(-3.2400000000000002 * var_x211);
        const double var_x213 = exp(2.8571428571428572 + var_x123);
        const double var_x214 = 1 + var_x213;
        const double var_x215 = 1102.5 * var_x212;
        const double var_x216 = pow(var_x206, (-2));
        const double var_x217 = 1 / (20 + var_x215 + 200 * var_x210 + 180 * var_x207);
        const double var_x218 = exp(2.5 - var_x120);
        const double var_x219 = 1 + var_x218;
        const double var_x220 = 1 / var_x219;
        const double var_x221 = exp(-3.0375000000000001 * var_x211);
        const double var_x222 = exp(5 + var_x123);
        const double var_x223 = 1 + var_x222;
        const double var_x224 = 562 * var_x221;
        const double var_x225 = 1 / (var_x224 + 80 * var_x207 + 31 * var_x220);
        const double var_x226 = pow(var_chaste_interface__calcium_dynamics__Ca_ss, 2);
        const double var_x227 = 1 / (1 + 399.99999999999994 * var_x226);
        const double var_x228 = 1 / (2 + 80 * var_x227);
        const double var_x229 = pow((0.0025000000000000005 + var_x226), (-2));
        const double var_x230 = exp(-4 + var_x150);
        const double var_x231 = 1 + var_x230;
        const double var_x232 = 1 / var_x231;
        const double var_x233 = exp(-6.328125 * pow((1 + 0.022222222222222223 * var_chaste_interface__membrane__V), 2));
        const double var_x234 = exp(4 + var_x150);
        const double var_x235 = 1 + var_x234;
        const double var_x236 = 85 * var_x233;
        const double var_x237 = 1 / (3 + var_x236 + 5 * var_x232);
        const double var_x238 = exp(3.3333333333333335 - var_x139);
        const double var_x239 = 1 + var_x238;
        const double var_x240 = exp(-0.88888888888888884 * pow((1 + 0.025000000000000001 * var_chaste_interface__membrane__V), 2));
        const double var_x241 = 1 / (0.80000000000000004 + 9.5 * var_x240);
        const double var_x242 = 0.001 + var_chaste_interface__calcium_dynamics__Ca_i;
        const double var_x243 = 1 + 0.00020000000000000001 / pow(var_x242, 2);
        const double var_x244 = 1 / var_x243;
        const double var_x245 = var_x244;
        const double var_x246 = 1 + 6.2499999999999997e-8 / pow(var_chaste_interface__calcium_dynamics__Ca_i, 2);
        const double var_x247 = 1 / (pow(var_x246, 2) * pow(var_chaste_interface__calcium_dynamics__Ca_i, 3));
        const double var_x248 = 1 / var_x246;
        const double var_x249 = 0.29999999999999999 + var_chaste_interface__calcium_dynamics__Ca_SR;
        const double var_x250 = pow(var_x249, (-2));
        const double var_x251 = 1 / (1 + 3 * var_x250);
        const double var_x252 = var_x251;
        const double var_x253 = pow(var_chaste_interface__calcium_dynamics__Ca_SR, (-2));
        const double var_x254 = 1 / (1 + 2.25 * var_x253);
        const double var_x255 = 1 / (2.5 - 1.5 * var_x254);
        const double var_x256 = var_x226 * var_x255;
        const double var_x257 = 1 / (0.059999999999999998 + 0.14999999999999999 * var_x256);
        const double var_x258 = var_x257 * var_chaste_interface__calcium_dynamics__R_prime;
        const double var_x259 = var_x256 * var_x258;
        const double var_x260 = 0.0091799999999999989 * var_x259;
        const double var_x261 = pow((0.44444444444444442 + var_x253), (-2));
        const double var_x262 = pow(var_chaste_interface__calcium_dynamics__Ca_SR, (-3));
        const double var_x263 = var_x261 * var_x262;
        const double var_x264 = -var_chaste_interface__calcium_dynamics__Ca_ss + var_chaste_interface__calcium_dynamics__Ca_SR;
        const double var_x265 = pow((1 - 0.59999999999999998 * var_x254), (-2));
        const double var_x266 = var_x264 * var_x265;
        const double var_x267 = var_x226 * var_x258 * var_x263 * var_x266;
        const double var_x268 = pow((0.40000000000000002 + var_x256), (-2));
        const double var_x269 = pow(var_chaste_interface__calcium_dynamics__Ca_ss, 4);
        const double var_x270 = var_x266 * var_x268;
        const double var_x271 = var_x270 * pow(var_chaste_interface__calcium_dynamics__Ca_ss, 3) * var_chaste_interface__calcium_dynamics__R_prime;
        const double var_x272 = var_x256 * var_x257 * var_x264;
        const double var_x273 = 0.00025000000000000001 + var_chaste_interface__calcium_dynamics__Ca_ss;
        const double var_x274 = 1 + 0.0001 / pow(var_x273, 2);
        const double var_x275 = 1 / var_x274;
        const double var_x276 = 0.094772024954610332 * NV_Ith_S(mParameters, 0);
        const double var_x277 = var_x275 * var_x276;
        const double var_x278 = 0.1836671543525969 * var_x259;
        const double var_x279 = var_x263 * var_chaste_interface__calcium_dynamics__R_prime;
        const double var_x280 = var_x275;
        const double var_x281 = var_x82 * var_chaste_interface__L_type_Ca_current_d_gate__d;
        const double var_x282 = -0.11249999999999999 + 0.067500000000000004 * var_x254;
        const double var_x283 = 0.0093748487085100543 * var_x52 * var_x75 * NV_Ith_S(mParameters, 0);
        const double var_x284 = 0.00034149519658644594 * var_x68;
        const double var_x285 = 0.00063181349969740233 * NV_Ith_S(mParameters, 0);
        const double var_x286 = var_x285 * var_x70;
        const double var_x287 = var_x285 * var_x97;
        
        // Matrix entries
        IJth(rJacobian, 0, 0) = mSetVoltageDerivativeToZero ? 0.0 : (-0.00088199999999999997 - var_x22 - 0.29399999999999998 * var_x27 - 0.0146 * var_x25 - 7.3662871954510793e-5 * var_x34 - 0.0024414715719063545 * var_x55 - 1.7923671391827739e-7 * var_x57 - 1.95361875 * var_x64 - 0.54050000000000009 * var_x49 - 0.22950000000000001 * var_x50 - 0.1176 * var_x26 - var_x51 * var_x53 - var_x67 * var_x69 + 0.03243 * var_x37 * var_x48 * var_x54 * var_x65);
        IJth(rJacobian, 1, 0) = 3.2206119162640899e-5 * var_x122 * var_x126 * var_x127 + 0.14285714285714285 * var_x124 * var_x129 / pow(var_x125, 2) - 0.10000000000000001 * var_x121 * var_x126 * var_x128;
        IJth(rJacobian, 2, 0) = 0.01488095238095238 * var_x131 * var_x135 * var_x137 - 0.041666666666666664 * var_x133 * var_x138 / pow(var_x134, 2) - 0.050000000000000003 * var_x132 * var_x135 * var_x136;
        IJth(rJacobian, 3, 0) = 5.1020408163265302e-7 * (-var_chaste_interface__slow_time_dependent_potassium_current_Xs_gate__Xs + 1 / var_x148) * (93.333333333333329 * var_x142 * var_x143 / pow(var_x144, 2) - 116.66666666666667 * var_x140 * var_x145 / pow(var_x141, (3 / 2))) / pow((0.057142857142857141 + var_x146), 2) + 0.071428571428571425 * var_x147 * var_x149 / pow(var_x148, 2);
        IJth(rJacobian, 4, 0) = 0.22148394241417499 * var_x158 * var_x163 / pow(var_x159, 3) - 0.20000000000000001 * var_x157 * var_x160 * var_x161 + 99.999999999999986 * var_x160 * var_x162 * (0.02 * var_x151 / pow(var_x152, 2) + 0.00050000000000000001 * var_x154 / pow(var_x155, 2)) / pow((var_x153 + var_x156), 2);
        IJth(rJacobian, 5, 0) = (-var_x166 - var_chaste_interface__fast_sodium_current_h_gate__h) * (((var_x168) ? (-0.008382352941176471 * var_x167) : (0)) + ((var_x168) ? (108035 * var_x169 + 0.21330000000000002 * var_x170) : (0.53361053361053368 * var_x171 / pow(var_x172, 2)))) - var_x173 * var_x174;
        IJth(rJacobian, 6, 0) = (-var_x166 - var_chaste_interface__fast_sodium_current_j_gate__j) * (((var_x168) ? (-0.00025500480000000003 * var_x178 + 0.0033402720000000005 * var_x175 * var_x177 / pow(var_x176, 2)) : (0.034200000000000001 * var_x182 + 0.059999999999999998 * var_x179 * var_x181 / pow(var_x180, 2))) + ((var_x168) ? (var_x189 + var_x188 * var_x190 * (3.0508668000000001e-7 * var_x184 - 6214.6032000000005 * var_x183) - 0.311 * var_x185 * var_x186 * var_x190 / pow(var_x187, 2)) : (0))) - var_x174 * var_x191;
        IJth(rJacobian, 7, 0) = 0.51020408163265307 * (-var_chaste_interface__L_type_Ca_current_d_gate__d + 1 / var_x203) * (-0.050000000000000003 * var_x192 / pow(var_x193, 2) + 0.27999999999999997 * var_x195 * var_x200 / pow(var_x196, 2) - 0.15076923076923074 * var_x197 * var_x198 / pow(var_x199, 2)) / pow((var_x201 + 0.7142857142857143 * var_x194), 2) + 0.13333333333333333 * var_x202 * var_x204 / pow(var_x203, 2);
        IJth(rJacobian, 8, 0) = 8.2270247479188195e-7 * (-var_chaste_interface__L_type_Ca_current_f_gate__f + 1 / var_x214) * (-var_x215 * (-0.23999999999999999 - 0.0088888888888888889 * var_chaste_interface__membrane__V) + 18 * var_x205 * var_x216 - 20 * var_x208 / pow(var_x209, 2)) / pow((0.018140589569160998 + var_x212 + 0.16326530612244897 * var_x207 + 0.18140589569160998 * var_x210), 2) - 0.14285714285714285 * var_x213 * var_x217 / pow(var_x214, 2);
        IJth(rJacobian, 9, 0) = 3.1661199832828864e-6 * (0.33000000000000002 - var_chaste_interface__L_type_Ca_current_f2_gate__f2 + 0.67000000000000004 / var_x223) * (-var_x224 * (-0.22500000000000001 - 0.0083333333333333332 * var_chaste_interface__membrane__V) + 8 * var_x205 * var_x216 - 3.1000000000000001 * var_x218 / pow(var_x219, 2)) / pow((var_x221 + 0.055160142348754451 * var_x220 + 0.14234875444839859 * var_x207), 2) - 0.095714285714285724 * var_x222 * var_x225 / pow(var_x223, 2);
        IJth(rJacobian, 11, 0) = 0.00013840830449826991 * (-var_chaste_interface__transient_outward_current_s_gate__s + 1 / var_x235) * (-var_x236 * (-0.28125 - 0.0062500000000000003 * var_chaste_interface__membrane__V) + var_x230 / pow(var_x231, 2)) / pow((0.035294117647058823 + var_x233 + 0.058823529411764705 * var_x232), 2) - 0.20000000000000001 * var_x234 * var_x237 / pow(var_x235, 2);
        IJth(rJacobian, 12, 0) = 0.16666666666666666 * var_x238 * var_x241 / pow(var_x239, 2) - 0.10526315789473684 * var_x240 * (-0.044444444444444446 - 0.0011111111111111111 * var_chaste_interface__membrane__V) * (-var_chaste_interface__transient_outward_current_r_gate__r + 1 / var_x239) / pow((0.084210526315789472 + var_x240), 2);
        IJth(rJacobian, 13, 0) = var_x245 * (-1.8701679591043107e-7 + 4.654119692734109e-8 * var_x34 + 1.1324417549496893e-10 * var_x57) * NV_Ith_S(mParameters, 0);
        IJth(rJacobian, 15, 0) = -var_x22 * var_x277;
        IJth(rJacobian, 17, 0) = (-1.8322591491224666e-7 - 0.003702968098535893 * var_x64 - 1.3962359078202328e-7 * var_x34 - 0.0093748487085100543 * var_x113 - 3.3973252648490677e-10 * var_x57) * NV_Ith_S(mParameters, 0);
        IJth(rJacobian, 18, 0) = (-0.00014500119818055383 * var_x50 - 9.2244770955820725e-6 * var_x25 - 7.4301267564414505e-5 * var_x26 - 0.00034149519658644594 * var_x49 - 0.00018575316891103626 * var_x27 - 1.5425546982578716e-6 * var_x55 - var_x284 * var_x67 + 2.0489711795186757e-5 * var_x37 * var_x48 * var_x54 * var_x65 + 0.0024686453990239287 * var_x58 * var_x62 * var_x63 * var_chaste_interface__sodium_dynamics__Na_i) * NV_Ith_S(mParameters, 0);
        IJth(rJacobian, 0, 1) = mSetVoltageDerivativeToZero ? 0.0 : (var_x71 * var_chaste_interface__rapid_time_dependent_potassium_current_Xr2_gate__Xr2);
        IJth(rJacobian, 1, 1) = -var_x129;
        IJth(rJacobian, 18, 1) = -var_x286 * var_chaste_interface__rapid_time_dependent_potassium_current_Xr2_gate__Xr2;
        IJth(rJacobian, 0, 2) = mSetVoltageDerivativeToZero ? 0.0 : (var_x71 * var_chaste_interface__rapid_time_dependent_potassium_current_Xr1_gate__Xr1);
        IJth(rJacobian, 2, 2) = -var_x138;
        IJth(rJacobian, 18, 2) = -var_x286 * var_chaste_interface__rapid_time_dependent_potassium_current_Xr1_gate__Xr1;
        IJth(rJacobian, 0, 3) = mSetVoltageDerivativeToZero ? 0.0 : (-0.23519999999999999 * var_x73);
        IJth(rJacobian, 3, 3) = -var_x149;
        IJth(rJacobian, 18, 3) = -0.00014860253512882901 * var_x73 * NV_Ith_S(mParameters, 0);
        IJth(rJacobian, 0, 4) = mSetVoltageDerivativeToZero ? 0.0 : (-44.513999999999996 * var_x76);
        IJth(rJacobian, 4, 4) = -var_x163;
        IJth(rJacobian, 17, 4) = -0.028124546125530163 * var_x76 * NV_Ith_S(mParameters, 0);
        IJth(rJacobian, 0, 5) = mSetVoltageDerivativeToZero ? 0.0 : (-var_x77 * var_chaste_interface__fast_sodium_current_j_gate__j);
        IJth(rJacobian, 5, 5) = -var_x173;
        IJth(rJacobian, 17, 5) = -var_x283 * var_chaste_interface__fast_sodium_current_j_gate__j;
        IJth(rJacobian, 0, 6) = mSetVoltageDerivativeToZero ? 0.0 : (-var_x77 * var_chaste_interface__fast_sodium_current_h_gate__h);
        IJth(rJacobian, 6, 6) = -var_x191;
        IJth(rJacobian, 17, 6) = -var_x283 * var_chaste_interface__fast_sodium_current_h_gate__h;
        IJth(rJacobian, 0, 7) = mSetVoltageDerivativeToZero ? 0.0 : (-var_x85);
        IJth(rJacobian, 7, 7) = -var_x204;
        IJth(rJacobian, 15, 7) = -var_x277 * var_x85;
        IJth(rJacobian, 0, 8) = mSetVoltageDerivativeToZero ? 0.0 : (-var_x88);
        IJth(rJacobian, 8, 8) = -var_x217;
        IJth(rJacobian, 15, 8) = -var_x277 * var_x88;
        IJth(rJacobian, 0, 9) = mSetVoltageDerivativeToZero ? 0.0 : (-var_x93);
        IJth(rJacobian, 9, 9) = -var_x225;
        IJth(rJacobian, 15, 9) = -var_x277 * var_x93;
        IJth(rJacobian, 0, 10) = mSetVoltageDerivativeToZero ? 0.0 : (-var_x96);
        IJth(rJacobian, 10, 10) = -var_x228;
        IJth(rJacobian, 15, 10) = -var_x277 * var_x96;
        IJth(rJacobian, 0, 11) = mSetVoltageDerivativeToZero ? 0.0 : (var_x98 * var_chaste_interface__transient_outward_current_r_gate__r);
        IJth(rJacobian, 11, 11) = -var_x237;
        IJth(rJacobian, 18, 11) = -var_x287 * var_chaste_interface__transient_outward_current_r_gate__r;
        IJth(rJacobian, 0, 12) = mSetVoltageDerivativeToZero ? 0.0 : (var_x98 * var_chaste_interface__transient_outward_current_s_gate__s);
        IJth(rJacobian, 12, 12) = -var_x241;
        IJth(rJacobian, 18, 12) = -var_x287 * var_chaste_interface__transient_outward_current_s_gate__s;
        IJth(rJacobian, 0, 13) = mSetVoltageDerivativeToZero ? 0.0 : (-var_x101 + 505.32730160794404 * var_x104 - 0.0079072731552699126 * var_x102 + 0.12379999999999999 * var_x103 * var_chaste_interface__calcium_dynamics__Ca_i);
        IJth(rJacobian, 13, 13) = var_x245 * (-0.0038240087783467445 - 4.5172766550841262e-11 * var_x247 + (-0.3192726109215599 * var_x104 - 3.9109255631269199e-5 * var_x100 - 2.4979609626472019e-6 * var_x102 + 3.9109255631269199e-5 * var_x103 * var_chaste_interface__calcium_dynamics__Ca_i) * NV_Ith_S(mParameters, 0)) + 0.00040000000000000002 * (0.0038 * var_chaste_interface__calcium_dynamics__Ca_ss + 2.40087783467447e-5 * var_chaste_interface__calcium_dynamics__Ca_SR - 0.0038240087783467445 * var_chaste_interface__calcium_dynamics__Ca_i - 0.00036138213240673005 * var_x248 - 0.00031590674984870116 * (0.00059199999999999997 * var_chaste_interface__membrane__V - 0.0079072731552699126 * log(2 * var_x102) + var_x101 * var_chaste_interface__calcium_dynamics__Ca_i - 0.00014732574390902159 * var_x30 * var_x56) * NV_Ith_S(mParameters, 0)) / (pow(var_x242, 3) * pow(var_x243, 2));
        IJth(rJacobian, 14, 13) = var_x252 * (0.00036000000000000002 + 6.7734375000000002e-10 * var_x247);
        IJth(rJacobian, 15, 13) = 1.1399999999999999 * var_x275;
        IJth(rJacobian, 17, 13) = 0.95781783276467958 * var_x104 * NV_Ith_S(mParameters, 0);
        IJth(rJacobian, 13, 14) = 2.40087783467447e-5 * var_x244;
        IJth(rJacobian, 14, 14) = var_x252 * (-0.00036000000000000002 - var_x260 - 0.0019583999999999999 * var_x267 + 0.013056 * var_x255 * var_x261 * var_x262 * var_x264 * var_x265 * var_x268 * var_x269 * var_chaste_interface__calcium_dynamics__R_prime) + 0.66666666666666674 * (0.00541875 * var_x248 + 0.00036000000000000002 * var_chaste_interface__calcium_dynamics__Ca_i - 0.00036000000000000002 * var_chaste_interface__calcium_dynamics__Ca_SR - var_x260 * var_x264) / (pow(var_x249, 3) * pow((0.33333333333333337 + var_x250), 2));
        IJth(rJacobian, 15, 14) = var_x280 * (var_x278 + 0.039182326261887342 * var_x267 - 0.26121550841258229 * var_x255 * var_x269 * var_x270 * var_x279);
        IJth(rJacobian, 16, 14) = 0.059999999999999998 * var_x279 * var_chaste_interface__calcium_dynamics__Ca_ss;
        IJth(rJacobian, 0, 15) = mSetVoltageDerivativeToZero ? 0.0 : (-var_x107);
        IJth(rJacobian, 10, 15) = -0.0030000000000000001 * var_x228 * var_x229 * var_chaste_interface__calcium_dynamics__Ca_ss + 6.2500000000000001e-5 * var_x229 * (0.40000000000000002 - var_chaste_interface__L_type_Ca_current_fCass_gate__fCass + 0.59999999999999998 * var_x227) * var_chaste_interface__calcium_dynamics__Ca_ss / pow((0.025000000000000001 + var_x227), 2);
        IJth(rJacobian, 13, 15) = 0.0038 * var_x244;
        IJth(rJacobian, 14, 15) = var_x252 * (var_x260 + 0.019584000000000001 * var_x271 - 0.018359999999999998 * var_x255 * var_x258 * var_x264 * var_chaste_interface__calcium_dynamics__Ca_ss);
        IJth(rJacobian, 15, 15) = var_x280 * (-1.1399999999999999 - var_x278 - 0.3918232626188734 * var_x271 - var_x107 * var_x276 + 0.36733430870519379 * var_x255 * var_x257 * var_x264 * var_chaste_interface__calcium_dynamics__Ca_ss * var_chaste_interface__calcium_dynamics__R_prime) + 0.00020000000000000001 * (1.1399999999999999 * var_chaste_interface__calcium_dynamics__Ca_i - 1.1399999999999999 * var_chaste_interface__calcium_dynamics__Ca_ss + var_x264 * var_x278 - var_x276 * ((var_x11) ? (-var_x281 + 374338.90822798351 * (-14.999998664311967 + var_chaste_interface__membrane__V) * (var_x281 + var_x81 * var_chaste_interface__L_type_Ca_current_d_gate__d)) : (var_x18 * var_x19))) / (pow(var_x273, 3) * pow(var_x274, 2));
        IJth(rJacobian, 16, 15) = var_x282 * var_chaste_interface__calcium_dynamics__R_prime;
        IJth(rJacobian, 14, 16) = -0.0091799999999999989 * var_x251 * var_x272;
        IJth(rJacobian, 15, 16) = 0.1836671543525969 * var_x272 * var_x275;
        IJth(rJacobian, 16, 16) = -0.0050000000000000001 + var_x282 * var_chaste_interface__calcium_dynamics__Ca_ss;
        IJth(rJacobian, 0, 17) = mSetVoltageDerivativeToZero ? 0.0 : (-1.95361875 * var_x109 - 396.37878066856405 * var_x114 - 0.00044197723172706476 * var_x110 - 0.90476301703109996 * var_x111 - 0.0077469905913117388 * var_x74 + 0.00122101171875 * var_x108 * var_x112 * var_chaste_interface__sodium_dynamics__Na_i);
        IJth(rJacobian, 13, 17) = 2.7924718156404655e-7 * var_x110 * var_x244 * NV_Ith_S(mParameters, 0);
        IJth(rJacobian, 17, 17) = (-0.003702968098535893 * var_x109 - 4.8946532376195178e-6 * var_x74 - 0.25043746461999444 * var_x114 - 8.377415446921396e-7 * var_x110 + 2.3143550615849332e-6 * var_x108 * var_x112 * var_chaste_interface__sodium_dynamics__Na_i) * NV_Ith_S(mParameters, 0);
        IJth(rJacobian, 18, 17) = (-0.00057164148818719966 * var_x111 + 0.0024686453990239287 * var_x108 * var_x58 - 1.5429033743899554e-6 * var_x108 * var_x112 * var_chaste_interface__sodium_dynamics__Na_i) * NV_Ith_S(mParameters, 0);
        IJth(rJacobian, 0, 18) = mSetVoltageDerivativeToZero ? 0.0 : (-30.15876723437 * var_x111 - 14.4387876365655 * var_x116 - 7.8538456339505203 * var_x117 - 6.1308080714001516 * var_x118 - 0.3900209056315565 * var_x115 - var_x119 * var_x69 + 0.86632725819392997 * var_x35 * var_x37 * var_x48 * var_x54 * var_x65);
        IJth(rJacobian, 18, 18) = (-0.00024642047334222399 * var_x115 - 0.009122620948046032 * var_x116 - 0.0049621656960694418 * var_x117 - 0.019054716272906658 * var_x111 - 0.0038735273035644113 * var_x118 - var_x119 * var_x284 + 0.00054735725688276197 * var_x35 * var_x37 * var_x48 * var_x54 * var_x65) * NV_Ith_S(mParameters, 0);
    }

    N_Vector CellTwoHitMechanism2025WithSacFromCellMLCvode::ComputeDerivedQuantities(double mCurrentTime, const N_Vector & rY)
    {
        // Inputs:
        // Time units: millisecond
        double var_chaste_interface__membrane__V = (mSetVoltageDerivativeToZero ? this->mFixedVoltage : NV_Ith_S(rY, 0));
        // Units: millivolt; Initial value: -85.23
        double var_chaste_interface__calcium_dynamics__Ca_i = NV_Ith_S(rY, 13);
        // Units: millimolar; Initial value: 0.000126
        double var_chaste_interface__sodium_dynamics__Na_i = NV_Ith_S(rY, 17);
        // Units: millimolar; Initial value: 8.604
        double var_chaste_interface__potassium_dynamics__K_i = NV_Ith_S(rY, 18);
        // Units: millimolar; Initial value: 136.89
        
        // Mathematics
        const double var_calcium_dynamics__Ca_o = 2; // millimolar
        const double var_membrane__F = 96485.341499999995; // coulomb_per_millimole
        const double var_membrane__R = 8314.4719999999998; // joule_per_mole_kelvin
        const double var_membrane__T = 310; // kelvin
        const double var_membrane__i_Stim_converted = GetIntracellularAreaStimulus(mCurrentTime); // uA_per_cm2
        const double var_piezo_current__enable_piezo = (mPiezoEnabled ? 1.0 : 0.0); // dimensionless
        const double var_piezo_current__g_Piezo_Ca = mPiezoGCa; // nanoS_per_picoF
        const double var_piezo_current__g_Piezo_K = mPiezoGK; // nanoS_per_picoF
        const double var_piezo_current__g_Piezo_Na = mPiezoGNa; // nanoS_per_picoF
        const double var_piezo_current__k_lambda = mPiezoKLambda; // dimensionless
        const double var_piezo_current__lambda_half = mPiezoLambdaHalf; // dimensionless
        const double var_piezo_current__scale_chronic = mPiezoScaleChronic; // dimensionless
        const double var_potassium_dynamics__K_o = 5.4000000000000004; // millimolar
        const double var_reversal_potentials__E_Ca = 0.5 * var_membrane__R * var_membrane__T * log(var_calcium_dynamics__Ca_o / var_chaste_interface__calcium_dynamics__Ca_i) / var_membrane__F; // millivolt
        const double var_reversal_potentials__E_K = var_membrane__R * var_membrane__T * log(var_potassium_dynamics__K_o / var_chaste_interface__potassium_dynamics__K_i) / var_membrane__F; // millivolt
        const double var_sodium_dynamics__Na_o = 140; // millimolar
        const double var_reversal_potentials__E_Na = var_membrane__R * var_membrane__T * log(var_sodium_dynamics__Na_o / var_chaste_interface__sodium_dynamics__Na_i) / var_membrane__F; // millivolt
        // Use stretch from mechanics solver (set via SetStretch()) for Piezo activation
        const double var_piezo_current__lambda_S = mStretch; // dimensionless
        const double var_piezo_current__eps = -1 + var_piezo_current__lambda_S; // dimensionless
        const double var_piezo_current__A = 1 / (1 + exp((-var_piezo_current__eps + var_piezo_current__lambda_half) / var_piezo_current__k_lambda)); // dimensionless
        const double var_piezo_current__i_Piezo_Ca = (-var_reversal_potentials__E_Ca + var_chaste_interface__membrane__V) * var_piezo_current__A * var_piezo_current__enable_piezo * var_piezo_current__g_Piezo_Ca * var_piezo_current__scale_chronic; // picoA_per_picoF
        const double var_piezo_current__i_Piezo_K = (-var_reversal_potentials__E_K + var_chaste_interface__membrane__V) * var_piezo_current__A * var_piezo_current__enable_piezo * var_piezo_current__g_Piezo_K * var_piezo_current__scale_chronic; // picoA_per_picoF
        const double var_piezo_current__i_Piezo_Na = (-var_reversal_potentials__E_Na + var_chaste_interface__membrane__V) * var_piezo_current__A * var_piezo_current__enable_piezo * var_piezo_current__g_Piezo_Na * var_piezo_current__scale_chronic; // picoA_per_picoF
        const double var_piezo_current__i_Piezo = var_piezo_current__i_Piezo_Ca + var_piezo_current__i_Piezo_K + var_piezo_current__i_Piezo_Na; // picoA_per_picoF

#if CHASTE_SUNDIALS_VERSION >= 60000
        N_Vector dqs = N_VNew_Serial(3, CvodeContextManager::Instance()->GetSundialsContext());
#else
        N_Vector dqs = N_VNew_Serial(3);
#endif
        NV_Ith_S(dqs, 0) = mCurrentTime;
        NV_Ith_S(dqs, 1) = var_piezo_current__i_Piezo;
        NV_Ith_S(dqs, 2) = var_membrane__i_Stim_converted;
        return dqs;
    }

template<>
void OdeSystemInformation<CellTwoHitMechanism2025WithSacFromCellMLCvode>::Initialise(void)
{
    this->mSystemName = "tentusscher_model_2006_epi";
    this->mFreeVariableName = "environment__time";
    this->mFreeVariableUnits = "millisecond";

    // NV_Ith_S(rY, 0):
    this->mVariableNames.push_back("membrane_voltage");
    this->mVariableUnits.push_back("millivolt");
    this->mInitialConditions.push_back(-85.23);

    // NV_Ith_S(rY, 1):
    this->mVariableNames.push_back("rapid_time_dependent_potassium_current_Xr1_gate__Xr1");
    this->mVariableUnits.push_back("dimensionless");
    this->mInitialConditions.push_back(0.00621);

    // NV_Ith_S(rY, 2):
    this->mVariableNames.push_back("rapid_time_dependent_potassium_current_Xr2_gate__Xr2");
    this->mVariableUnits.push_back("dimensionless");
    this->mInitialConditions.push_back(0.4712);

    // NV_Ith_S(rY, 3):
    this->mVariableNames.push_back("slow_time_dependent_potassium_current_Xs_gate__Xs");
    this->mVariableUnits.push_back("dimensionless");
    this->mInitialConditions.push_back(0.0095);

    // NV_Ith_S(rY, 4):
    this->mVariableNames.push_back("fast_sodium_current_m_gate__m");
    this->mVariableUnits.push_back("dimensionless");
    this->mInitialConditions.push_back(0.00172);

    // NV_Ith_S(rY, 5):
    this->mVariableNames.push_back("fast_sodium_current_h_gate__h");
    this->mVariableUnits.push_back("dimensionless");
    this->mInitialConditions.push_back(0.7444);

    // NV_Ith_S(rY, 6):
    this->mVariableNames.push_back("fast_sodium_current_j_gate__j");
    this->mVariableUnits.push_back("dimensionless");
    this->mInitialConditions.push_back(0.7045);

    // NV_Ith_S(rY, 7):
    this->mVariableNames.push_back("L_type_Ca_current_d_gate__d");
    this->mVariableUnits.push_back("dimensionless");
    this->mInitialConditions.push_back(3.373e-05);

    // NV_Ith_S(rY, 8):
    this->mVariableNames.push_back("L_type_Ca_current_f_gate__f");
    this->mVariableUnits.push_back("dimensionless");
    this->mInitialConditions.push_back(0.7888);

    // NV_Ith_S(rY, 9):
    this->mVariableNames.push_back("L_type_Ca_current_f2_gate__f2");
    this->mVariableUnits.push_back("dimensionless");
    this->mInitialConditions.push_back(0.9755);

    // NV_Ith_S(rY, 10):
    this->mVariableNames.push_back("L_type_Ca_current_fCass_gate__fCass");
    this->mVariableUnits.push_back("dimensionless");
    this->mInitialConditions.push_back(0.9953);

    // NV_Ith_S(rY, 11):
    this->mVariableNames.push_back("transient_outward_current_s_gate__s");
    this->mVariableUnits.push_back("dimensionless");
    this->mInitialConditions.push_back(0.999998);

    // NV_Ith_S(rY, 12):
    this->mVariableNames.push_back("transient_outward_current_r_gate__r");
    this->mVariableUnits.push_back("dimensionless");
    this->mInitialConditions.push_back(2.42e-08);

    // NV_Ith_S(rY, 13):
    this->mVariableNames.push_back("calcium_dynamics__Ca_i");
    this->mVariableUnits.push_back("millimolar");
    this->mInitialConditions.push_back(0.000126);

    // NV_Ith_S(rY, 14):
    this->mVariableNames.push_back("calcium_dynamics__Ca_SR");
    this->mVariableUnits.push_back("millimolar");
    this->mInitialConditions.push_back(3.64);

    // NV_Ith_S(rY, 15):
    this->mVariableNames.push_back("calcium_dynamics__Ca_ss");
    this->mVariableUnits.push_back("millimolar");
    this->mInitialConditions.push_back(0.00036);

    // NV_Ith_S(rY, 16):
    this->mVariableNames.push_back("calcium_dynamics__R_prime");
    this->mVariableUnits.push_back("dimensionless");
    this->mInitialConditions.push_back(0.9073);

    // NV_Ith_S(rY, 17):
    this->mVariableNames.push_back("sodium_dynamics__Na_i");
    this->mVariableUnits.push_back("millimolar");
    this->mInitialConditions.push_back(8.604);

    // NV_Ith_S(rY, 18):
    this->mVariableNames.push_back("potassium_dynamics__K_i");
    this->mVariableUnits.push_back("millimolar");
    this->mInitialConditions.push_back(136.89);

    // mParameters[0]:
    this->mParameterNames.push_back("membrane_capacitance");
    this->mParameterUnits.push_back("microF");

    // Derived Quantity index [0]:
    this->mDerivedQuantityNames.push_back("environment__time");
    this->mDerivedQuantityUnits.push_back("millisecond");

    // Derived Quantity index [1]:
    this->mDerivedQuantityNames.push_back("membrane_ionic_current");
    this->mDerivedQuantityUnits.push_back("picoA_per_picoF");

    // Derived Quantity index [2]:
    this->mDerivedQuantityNames.push_back("membrane_stimulus_current");
    this->mDerivedQuantityUnits.push_back("uA_per_cm2");

    this->mInitialised = true;
}

void CellTwoHitMechanism2025WithSacFromCellMLCvode::SetAlphaIKs(double alpha)
{
    alpha_iKs = alpha;
    // std::cout << "DEBUG: alpha_iKs is now = " << alpha_iKs << std::endl;
}

void CellTwoHitMechanism2025WithSacFromCellMLCvode::SetPiezoEnabled(bool enabled)
{
    mPiezoEnabled = enabled;
}

void CellTwoHitMechanism2025WithSacFromCellMLCvode::SetPiezoParameters(double scale_chronic, double lambda_half, double k_lambda)
{
    mPiezoScaleChronic = scale_chronic;
    mPiezoLambdaHalf = lambda_half;
    mPiezoKLambda = k_lambda;
}

void CellTwoHitMechanism2025WithSacFromCellMLCvode::SetPiezoConductances(double g_Na, double g_K, double g_Ca)
{
    mPiezoGNa = g_Na;
    mPiezoGK = g_K;
    mPiezoGCa = g_Ca;
}

double CellTwoHitMechanism2025WithSacFromCellMLCvode::GetIntracellularCalciumConcentration()
{
    N_Vector rY = rGetStateVariables();
    return NV_Ith_S(rY, 13); // Ca_i is state variable 13
}

// Serialization for Boost >= 1.36
#include "SerializationExportWrapperForCpp.hpp"
CHASTE_CLASS_EXPORT(CellTwoHitMechanism2025WithSacFromCellMLCvode)

#endif // CHASTE_CVODE
