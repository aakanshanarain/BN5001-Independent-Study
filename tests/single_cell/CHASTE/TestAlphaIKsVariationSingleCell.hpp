#ifndef TESTALPHAIKSVARIATIONSINGLECELL_HPP_
#define TESTALPHAIKSVARIATIONSINGLECELL_HPP_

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
#include <iomanip>

class TestAlphaIKsVariationSingleCell : public CxxTest::TestSuite
{
public:
    void TestAlphaIKsVariation()
    {
        std::vector<double> alphas = {1.0, 0.70, 0.50, 0.35};
        OutputFileHandler handler("BN5001_Experiments/AlphaIKsVariationSingleCell", false);
        
        out_stream p_metrics_file = handler.OpenOutputFile("AlphaIKsVariationSingleCell_metrics.txt");
        *p_metrics_file << "Alpha_IKs\tAPD90_ms\tUpstroke_Velocity_mV_ms\tPeak_Potential_mV\tResting_Potential_mV\tAP_Amplitude_mV\tEADs\n";
        
        boost::shared_ptr<RegularStimulus> p_stimulus;
        boost::shared_ptr<AbstractIvpOdeSolver> p_solver;
        boost::shared_ptr<CellTwoHitMechanism2025FromCellMLCvode> p_model(
            new CellTwoHitMechanism2025FromCellMLCvode(p_solver, p_stimulus));

        boost::shared_ptr<RegularStimulus> p_regular_stim = p_model->UseCellMLDefaultStimulus();
        double BCL = 1000.0;
        p_regular_stim->SetPeriod(BCL);

        p_model->SetTolerances(1e-8, 1e-8);
        p_model->SetMaxSteps(1000000);
        
        p_model->SetPiezoEnabled(false);
        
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

        for (double alpha : alphas)
        {
            std::cout << "Testing alpha_IKs = " << alpha << " (single cell)" << std::endl;
            
            try
            {
                p_model->SetStateVariables(baseline_state);
                p_model->SetAlphaIKs(alpha);
                
                double total_end_time = 50 * BCL;
                
                OdeSolution solution = p_model->Compute(start_time, total_end_time, sampling_timestep);
                solution.CalculateDerivedQuantitiesAndParameters(p_model.get());
                
                unsigned steps_per_row = 1u;
                bool clean_dir = false;
                unsigned precision = 6u;
                bool include_derived_quantities = true;
                std::stringstream filename;
                filename << "AlphaIKsVariationSingleCell_alpha" << alpha;
                solution.WriteToFile("BN5001_Experiments/AlphaIKsVariationSingleCell", filename.str(), "ms",
                                   steps_per_row, clean_dir, precision, include_derived_quantities);
                
                std::vector<double> voltages = solution.GetAnyVariable("membrane_voltage");
                CellProperties cell_props(voltages, solution.rGetTimes());
                
                double apd90 = cell_props.GetLastActionPotentialDuration(90.0);
                std::vector<double> upstroke_velocities = cell_props.GetMaxUpstrokeVelocities();
                double max_upstroke_velocity = upstroke_velocities.empty() ? 0.0 : upstroke_velocities.back();
                double peak_potential = cell_props.GetLastPeakPotential();
                double resting_potential = cell_props.GetLastRestingPotential();
                double ap_amplitude = cell_props.GetLastActionPotentialAmplitude();
                
                std::vector<unsigned> above_threshold_depols = cell_props.GetNumberOfAboveThresholdDepolarisationsForAllAps();
                bool has_eads = false;
                if (!above_threshold_depols.empty())
                {
                    has_eads = above_threshold_depols.back() > 1;
                }
                
                std::cout << "Alpha = " << alpha << ": APD90 = " << apd90 << " ms, Upstroke velocity = " 
                          << max_upstroke_velocity << " mV/ms, Peak = " << peak_potential 
                          << " mV, Resting = " << resting_potential << " mV, Amplitude = " 
                          << ap_amplitude << " mV, EADs = " << (has_eads ? "Yes" : "No") << std::endl;
                
                *p_metrics_file << alpha << "\t" << apd90 << "\t" << max_upstroke_velocity << "\t" 
                               << peak_potential << "\t" << resting_potential << "\t" << ap_amplitude 
                               << "\t" << (has_eads ? "Yes" : "No") << "\n";
            }
            catch (const Exception& e)
            {
                std::cout << "Error with alpha = " << alpha << ": " << e.GetMessage() << std::endl;
                *p_metrics_file << alpha << "\tERROR\tERROR\tERROR\tERROR\tERROR\tERROR\n";
            }
        }
        
        p_metrics_file->close();
    }
};

#endif /*TESTALPHAIKSVARIATIONSINGLECELL_HPP_*/
