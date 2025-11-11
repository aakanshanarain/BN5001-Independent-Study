#ifndef TESTCHRONICNORMALPACINGMONODOMAIN_HPP_
#define TESTCHRONICNORMALPACINGMONODOMAIN_HPP_

#include <cxxtest/TestSuite.h>
#include "MonodomainProblem.hpp"
#include "SimpleStimulus.hpp"
#include "RegularStimulus.hpp"
#include "PetscSetupAndFinalize.hpp"
#include "TwoHitMechanism2025Cvode.hpp"
#include "AbstractCardiacCellFactory.hpp"
#include "OutputFileHandler.hpp"
#include "AbstractCardiacCellInterface.hpp"
#include "CellProperties.hpp"
#include "PropagationPropertiesCalculator.hpp"
#include "DistributedTetrahedralMesh.hpp"
#include "HeartConfig.hpp"
#include "Hdf5DataReader.hpp"
#include "OdeSolution.hpp"
#include <vector>
#include <map>
#include <sstream>
#include <cmath>
#include <string>

class ChronicNormalPacingCellFactory : public AbstractCardiacCellFactory<2>
{
private:
    boost::shared_ptr<RegularStimulus> mpStimulus;
    double mAlphaIKs;
    bool mPiezoEnabled;
    double mPiezoGNa;
    double mPiezoGK;
    double mPiezoGCa;
    double mBCL;

public:
    ChronicNormalPacingCellFactory(double alpha_IKs = 1.0, bool piezo_enabled = true,
                                       double g_Na = 0.0, double g_K = 0.0, double g_Ca = 0.0,
                                       double BCL = 1000.0)
        : AbstractCardiacCellFactory<2>(),
          mpStimulus(new RegularStimulus(-5e5, 0.5, BCL, 0.0)),
          mAlphaIKs(alpha_IKs),
          mPiezoEnabled(piezo_enabled),
          mPiezoGNa(g_Na),
          mPiezoGK(g_K),
          mPiezoGCa(g_Ca),
          mBCL(BCL)
    {
    }

    void SetAlphaIKs(double alpha_IKs)
    {
        mAlphaIKs = alpha_IKs;
    }

    void SetPiezoEnabled(bool piezo_enabled)
    {
        mPiezoEnabled = piezo_enabled;
    }

    void SetPiezoConductances(double g_Na, double g_K, double g_Ca)
    {
        mPiezoGNa = g_Na;
        mPiezoGK = g_K;
        mPiezoGCa = g_Ca;
    }

    AbstractCardiacCellInterface* CreateCardiacCellForTissueNode(Node<2>* pNode)
    {
        double x = pNode->rGetLocation()[0];
        double y = pNode->rGetLocation()[1];

            boost::shared_ptr<AbstractStimulusFunction> stimulus;
            if (x < 0.15 && y < 0.1)
            {
                stimulus = mpStimulus;
            }
            else
            {
                stimulus = boost::shared_ptr<RegularStimulus>(new RegularStimulus(0.0, 0.0, mBCL, 0.0));
            }

        AbstractCardiacCellInterface* p_cell = 
            new CellTwoHitMechanism2025FromCellMLCvode(mpSolver, stimulus);

        CellTwoHitMechanism2025FromCellMLCvode* piezo_cell = 
            dynamic_cast<CellTwoHitMechanism2025FromCellMLCvode*>(p_cell);
        
        if (piezo_cell)
        {
            piezo_cell->SetAlphaIKs(mAlphaIKs);
            piezo_cell->SetPiezoEnabled(mPiezoEnabled);
            
            double lam_phase = (0.5 * M_PI) - 2 * M_PI * (300.0 / mBCL);
            piezo_cell->SetStretchParameters(0.019, 0.006, mBCL, lam_phase);
            
            piezo_cell->SetPiezoConductances(mPiezoGNa, mPiezoGK, mPiezoGCa);
            piezo_cell->SetPiezoParameters(1.3, 0.018, 0.010);
        }

        return p_cell;
    }
};

class TestChronicNormalPacingMonodomain : public CxxTest::TestSuite
{
public:
    void TestChronicNormalPacing()
    {
        double wNa = 1.0, wK = 0.20, wCa = 0.80;
        double s = wNa + wK + wCa;
        double g_total = 8.0e-3;
        double gNa = wNa/s * g_total;
        double gK = wK/s * g_total;
        double gCa = wCa/s * g_total;
        
        double BCL = 1000.0;
        std::vector<double> alphas = {1.0, 0.7, 0.5, 0.35};
        
        OutputFileHandler handler("BN5001_Experiments/ChronicNormalPacingMonodomain", false);
        
        DistributedTetrahedralMesh<2,2> mesh;
        mesh.ConstructRegularSlabMesh(0.02, 0.3, 0.2);
        
        HeartConfig::Instance()->SetOdePdeAndPrintingTimeSteps(0.01, 0.01, 1.0);
        HeartConfig::Instance()->SetSimulationDuration(5000.0);
        HeartConfig::Instance()->SetOutputDirectory("BN5001_Experiments/ChronicNormalPacingMonodomain");
        
        HeartConfig::Instance()->SetIntracellularConductivities(Create_c_vector(1.75, 0.19));
        // HeartConfig::Instance()->SetExtracellularConductivities(Create_c_vector(6.2, 2.4));
        
        HeartConfig::Instance()->SetSurfaceAreaToVolumeRatio(1400); 
        HeartConfig::Instance()->SetCapacitance(1.0);           
        
        HeartConfig::Instance()->SetVisualizeWithMeshalyzer(true);
        HeartConfig::Instance()->SetVisualizeWithCmgui(true);
        HeartConfig::Instance()->SetVisualizeWithVtk(true);
        
        out_stream p_metrics_file = handler.OpenOutputFile("ChronicNormalPacingMonodomain_metrics.txt");
        *p_metrics_file << "Alpha_IKs\tPiezo_Enabled\tAPD90_ms\tUpstroke_Velocity_mV_ms\tPeak_Potential_mV\tResting_Potential_mV\tEADs\n";
        
        std::cout << "\nPiezo enabled" << std::endl;
        for (double alpha : alphas)
        {
            std::cout << "Testing alpha_IKs = " << alpha << " (with piezo)" << std::endl;
            runTest(alpha, true, gNa, gK, gCa, BCL, &mesh, p_metrics_file);
        }
        
        std::cout << "\nPiezo disabled" << std::endl;
        for (double alpha : alphas)
        {
            std::cout << "Testing alpha_IKs = " << alpha << " (without piezo)" << std::endl;
            runTest(alpha, false, gNa, gK, gCa, BCL, &mesh, p_metrics_file);
        }
        
        p_metrics_file->close();
    }

private:
    void runTest(double alpha, bool piezo_on, double gNa, double gK, double gCa, double BCL,
                     DistributedTetrahedralMesh<2,2>* mesh, out_stream p_metrics_file)
    {
        try
        {
            ChronicNormalPacingCellFactory cell_factory(alpha, piezo_on, gNa, gK, gCa, BCL);
            
            MonodomainProblem<2> monodomain_problem(&cell_factory);
            monodomain_problem.SetMesh(mesh);

            monodomain_problem.Initialise();
            
            std::string output_dir = "BN5001_Experiments/ChronicNormalPacingMonodomain/alpha" + std::to_string(alpha) + "_piezo" + (piezo_on ? "ON" : "OFF");
            HeartConfig::Instance()->SetOutputDirectory(output_dir);
            HeartConfig::Instance()->SetOutputFilenamePrefix("chronic_normal_pacing");
            
            monodomain_problem.Solve();
            
            Hdf5DataReader data_reader = monodomain_problem.GetDataReader();
            PropagationPropertiesCalculator ppc(&data_reader);
            
            std::vector<double> times = data_reader.GetUnlimitedDimensionValues();
            std::vector<double> voltages_node0 = data_reader.GetVariableOverTime("V", 0);
            std::vector<double> voltages_node1 = data_reader.GetVariableOverTime("V", 1);
            
            CellProperties cell_props(voltages_node0, times);
            double apd90 = cell_props.GetLastActionPotentialDuration(90.0);
            std::vector<double> upstroke_velocities = cell_props.GetMaxUpstrokeVelocities();
            double max_upstroke_velocity = upstroke_velocities.empty() ? 0.0 : upstroke_velocities.back();
            double peak_potential = cell_props.GetLastPeakPotential();
            double resting_potential = cell_props.GetLastRestingPotential();
            
            std::vector<unsigned> above_threshold_depols = cell_props.GetNumberOfAboveThresholdDepolarisationsForAllAps();
            bool has_eads = false;
            if (!above_threshold_depols.empty())
            {
                has_eads = above_threshold_depols.back() > 1;
            }
            
            std::cout << "Alpha = " << alpha << ", Piezo = " << (piezo_on ? "ON" : "OFF") 
                      << ": APD90 = " << apd90 << " ms, Upstroke velocity = " 
                      << max_upstroke_velocity << " mV/ms, Peak = " << peak_potential 
                      << " mV, Resting = " << resting_potential << " mV, EADs = " << (has_eads ? "Yes" : "No") << std::endl;
            
            *p_metrics_file << alpha << "\t" << (piezo_on ? "Yes" : "No") << "\t" << apd90 << "\t" 
                           << max_upstroke_velocity << "\t" << peak_potential << "\t" 
                           << resting_potential << "\t"
                           << (has_eads ? "Yes" : "No") << "\n";
        }
        catch (const Exception& e)
        {
            std::cout << "Error with alpha = " << alpha << ", piezo = " << (piezo_on ? "ON" : "OFF") 
                      << ": " << e.GetMessage() << std::endl;
            *p_metrics_file << alpha << "\t" << (piezo_on ? "Yes" : "No") << "\tERROR\tERROR\tERROR\tERROR\tERROR\tERROR\n";
        }
    }
};

#endif /*TESTCHRONICNORMALPACINGMONODOMAIN_HPP_*/
