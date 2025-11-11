#ifndef TESTCHRONICFASTERPACINGSINGLECELL_HPP_
#define TESTCHRONICFASTERPACINGSINGLECELL_HPP_

#include <cxxtest/TestSuite.h>
#include "TwoHitMechanism2025Cvode.hpp"
#include "SimpleStimulus.hpp"
#include "OutputFileHandler.hpp"
#include "AbstractCvodeCell.hpp"
#include "RegularStimulus.hpp"
#include "SteadyStateRunner.hpp"
#include "FakePetscSetup.hpp"
#include "CellProperties.hpp"
#include "HeartConfig.hpp"
#include "OdeSolution.hpp"
#include <vector>
#include <map>
#include <sstream>
#include <cmath>
#include <iomanip>


class TestChronicFasterPacingSingleCell : public CxxTest::TestSuite
{
public:
    void TestChronicFasterPacing()
    {
        double wNa = 1.0, wK = 0.20, wCa = 0.80;
        double s = wNa + wK + wCa;
        double g_total = 8.0e-3;
        double gNa = wNa/s * g_total;
        double gK = wK/s * g_total;
        double gCa = wCa/s * g_total;
        
        double BCL = 400.0;
        std::vector<double> alphas = {1.0, 0.7, 0.5, 0.35};
        
        OutputFileHandler handler("BN5001_Experiments/ChronicFasterPacingSingleCell", false);
        
        out_stream p_metrics_file = handler.OpenOutputFile("ChronicFasterPacingSingleCell_metrics.txt");
        *p_metrics_file << "Alpha_IKs\tPiezo_Enabled\tAP_Index\tAPD90_ms\tUpstroke_Velocity_mV_ms\tPeak_Potential_mV\tResting_Potential_mV\tAP_Amplitude_mV\tEADs\n";
        
        boost::shared_ptr<RegularStimulus> p_stimulus;
        boost::shared_ptr<AbstractIvpOdeSolver> p_solver;
        boost::shared_ptr<CellTwoHitMechanism2025FromCellMLCvode> p_model(
            new CellTwoHitMechanism2025FromCellMLCvode(p_solver, p_stimulus));

        boost::shared_ptr<RegularStimulus> p_regular_stim = p_model->UseCellMLDefaultStimulus();
        p_regular_stim->SetPeriod(BCL);

        p_model->SetTolerances(1e-8, 1e-8);
        p_model->SetMaxSteps(1000000);
        
        _generic_N_Vector* cvode_state = p_model->GetStateVariables();
        std::vector<double> baseline_state;
        baseline_state.resize(p_model->GetNumberOfStateVariables());
        for (unsigned i = 0; i < p_model->GetNumberOfStateVariables(); ++i)
        {
            baseline_state[i] = NV_Ith_S(cvode_state, i);
        }

        double max_timestep = 0.1;
        p_model->SetMaxTimestep(max_timestep);
        double sampling_timestep = max_timestep;
        double start_time = 0.0;
        double end_time = BCL;

        std::cout << "\nPiezo enabled" << std::endl;
        for (double alpha : alphas)
        {
            std::cout << "Testing alpha_IKs = " << alpha << " (with piezo)" << std::endl;
            runTest(alpha, true, gNa, gK, gCa, BCL, p_model, baseline_state, 
                        start_time, end_time, sampling_timestep, p_metrics_file);
        }
        
        std::cout << "\nPiezo disabled" << std::endl;
        for (double alpha : alphas)
        {
            std::cout << "Testing alpha_IKs = " << alpha << " (no piezo)" << std::endl;
            runTest(alpha, false, gNa, gK, gCa, BCL, p_model, baseline_state, 
                        start_time, end_time, sampling_timestep, p_metrics_file);
        }
        
        p_metrics_file->close();
    }

private:
    void runTest(double alpha, bool piezo_on, double gNa, double gK, double gCa, double BCL,
                     boost::shared_ptr<CellTwoHitMechanism2025FromCellMLCvode> p_model,
                     const std::vector<double>& baseline_state, double start_time, double end_time,
                     double sampling_timestep, out_stream p_metrics_file)
    {
        try
        {
            p_model->SetStateVariables(baseline_state);
            
            p_model->SetAlphaIKs(alpha);
            p_model->SetPiezoEnabled(piezo_on);
            
            double lam_phase = (0.5 * M_PI) - 2 * M_PI * (300.0 / BCL);
            p_model->SetStretchParameters(0.019, 0.006, BCL, lam_phase);
            
            p_model->SetPiezoConductances(gNa, gK, gCa);
            p_model->SetPiezoParameters(1, 0.021, 0.010);
            
            double total_end_time = 50 * BCL;
            
            OdeSolution solution = p_model->Compute(start_time, total_end_time, sampling_timestep);
            solution.CalculateDerivedQuantitiesAndParameters(p_model.get());
            
            unsigned steps_per_row = 1u;
            bool clean_dir = false;
            unsigned precision = 6u;
            bool include_derived_quantities = true;
            std::stringstream filename;
            filename << "ChronicFasterPacing_alpha" << alpha << "_piezo" << (piezo_on ? "ON" : "OFF");
            solution.WriteToFile("BN5001_Experiments/ChronicFasterPacingSingleCell", filename.str(), "ms",
                               steps_per_row, clean_dir, precision, include_derived_quantities);
            
            std::vector<double> voltages = solution.GetAnyVariable("membrane_voltage");
            CellProperties cell_props(voltages, solution.rGetTimes());
            
            std::vector<double> all_apd90s = cell_props.GetAllActionPotentialDurations(90.0);
            std::vector<double> all_upstroke_velocities = cell_props.GetMaxUpstrokeVelocities();
            std::vector<double> all_peak_potentials = cell_props.GetPeakPotentials();
            std::vector<double> all_resting_potentials = cell_props.GetRestingPotentials();
            std::vector<double> all_ap_amplitudes = cell_props.GetActionPotentialAmplitudes();
            std::vector<unsigned> all_above_threshold_depols = cell_props.GetNumberOfAboveThresholdDepolarisationsForAllAps();
            
            unsigned num_aps = all_apd90s.size();
            
            for (unsigned ap_idx = 0; ap_idx < num_aps; ap_idx++)
            {
                double apd90 = all_apd90s[ap_idx];
                double upstroke_velocity = (ap_idx < all_upstroke_velocities.size()) ? all_upstroke_velocities[ap_idx] : 0.0;
                double peak_potential = (ap_idx < all_peak_potentials.size()) ? all_peak_potentials[ap_idx] : 0.0;
                double resting_potential = (ap_idx < all_resting_potentials.size()) ? all_resting_potentials[ap_idx] : 0.0;
                double ap_amplitude = (ap_idx < all_ap_amplitudes.size()) ? all_ap_amplitudes[ap_idx] : 0.0;
                bool has_eads = (ap_idx < all_above_threshold_depols.size()) ? (all_above_threshold_depols[ap_idx] > 1) : false;
                
                *p_metrics_file << alpha << "\t" << (piezo_on ? "Yes" : "No") << "\t" << ap_idx << "\t" 
                               << apd90 << "\t" << upstroke_velocity << "\t" << peak_potential << "\t" 
                               << resting_potential << "\t" << ap_amplitude << "\t" 
                               << (has_eads ? "Yes" : "No") << "\n";
            }
            
            double last_apd90 = all_apd90s.back();
            double last_upstroke_velocity = all_upstroke_velocities.empty() ? 0.0 : all_upstroke_velocities.back();
            double last_peak_potential = all_peak_potentials.empty() ? 0.0 : all_peak_potentials.back();
            double last_resting_potential = all_resting_potentials.empty() ? 0.0 : all_resting_potentials.back();
            double last_ap_amplitude = all_ap_amplitudes.empty() ? 0.0 : all_ap_amplitudes.back();
            bool last_has_eads = all_above_threshold_depols.empty() ? false : (all_above_threshold_depols.back() > 1);
            
            std::cout << "Alpha = " << alpha << ", Piezo = " << (piezo_on ? "ON" : "OFF") 
                      << " (Total APs: " << num_aps << ")" << std::endl;
            std::cout << "  Last AP: APD90 = " << last_apd90 << " ms, Upstroke velocity = " 
                      << last_upstroke_velocity << " mV/ms, Peak = " << last_peak_potential 
                      << " mV, Resting = " << last_resting_potential << " mV, Amplitude = " 
                      << last_ap_amplitude << " mV, EADs = " << (last_has_eads ? "Yes" : "No") << std::endl;
            
            if (num_aps > 1)
            {
                double mean_apd90 = 0.0, mean_upstroke = 0.0, mean_peak = 0.0, mean_resting = 0.0, mean_amplitude = 0.0;
                for (unsigned i = 0; i < num_aps; i++)
                {
                    mean_apd90 += all_apd90s[i];
                    if (i < all_upstroke_velocities.size()) mean_upstroke += all_upstroke_velocities[i];
                    if (i < all_peak_potentials.size()) mean_peak += all_peak_potentials[i];
                    if (i < all_resting_potentials.size()) mean_resting += all_resting_potentials[i];
                    if (i < all_ap_amplitudes.size()) mean_amplitude += all_ap_amplitudes[i];
                }
                mean_apd90 /= num_aps;
                mean_upstroke /= num_aps;
                mean_peak /= num_aps;
                mean_resting /= num_aps;
                mean_amplitude /= num_aps;
                
                std::cout << "  Mean across all APs: APD90 = " << mean_apd90 << " ms, Upstroke = " 
                          << mean_upstroke << " mV/ms, Peak = " << mean_peak << " mV, Resting = " 
                          << mean_resting << " mV, Amplitude = " << mean_amplitude << " mV" << std::endl;
            }
        }
        catch (const Exception& e)
        {
            std::cout << "Error with alpha = " << alpha << ", piezo = " << (piezo_on ? "ON" : "OFF") 
                      << ": " << e.GetMessage() << std::endl;
            *p_metrics_file << alpha << "\t" << (piezo_on ? "Yes" : "No") << "\t0\tERROR\tERROR\tERROR\tERROR\tERROR\tERROR\n";
        }
    }
    
};

#endif /*TESTCHRONICFASTERPACINGSINGLECELL_HPP_*/
