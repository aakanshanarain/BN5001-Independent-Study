#ifndef TESTPIEZOACTIVATIONMONODOMAIN_HPP_
#define TESTPIEZOACTIVATIONMONODOMAIN_HPP_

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
#include <string>

class PiezoActivationCellFactory : public AbstractCardiacCellFactory<2>
{
private:
    boost::shared_ptr<RegularStimulus> mpStimulus;
    double mPiezoScaleChronic;
    double mLambdaHalf;
    double mKLambda;
    double mPiezoGNa;
    double mPiezoGK;
    double mPiezoGCa;

public:
    PiezoActivationCellFactory(double piezo_scale = 1.0, double lambda_half = 0.042, double k_lambda = 0.010,
                                     double g_Na = 0.0, double g_K = 0.0, double g_Ca = 0.0)
        : AbstractCardiacCellFactory<2>(),
          mpStimulus(new RegularStimulus(-5e5, 0.5, 1000.0, 0.0)),
          mPiezoScaleChronic(piezo_scale),
          mLambdaHalf(lambda_half),
          mKLambda(k_lambda),
          mPiezoGNa(g_Na),
          mPiezoGK(g_K),
          mPiezoGCa(g_Ca)
    {
    }

    void SetPiezoParameters(double piezo_scale, double lambda_half, double k_lambda)
    {
        mPiezoScaleChronic = piezo_scale;
        mLambdaHalf = lambda_half;
        mKLambda = k_lambda;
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
        boost::shared_ptr<AbstractStimulusFunction> stimulus;
        if (x < 0.05)
        {
            stimulus = mpStimulus;
        }
        else
        {
            stimulus = boost::shared_ptr<RegularStimulus>(new RegularStimulus(0.0, 0.0, 1000.0, 0.0));
        }

        AbstractCardiacCellInterface* p_cell = 
            new CellTwoHitMechanism2025FromCellMLCvode(mpSolver, stimulus);

        CellTwoHitMechanism2025FromCellMLCvode* piezo_cell = 
            dynamic_cast<CellTwoHitMechanism2025FromCellMLCvode*>(p_cell);
        
        if (piezo_cell)
        {
            piezo_cell->SetAlphaIKs(1.0);
            piezo_cell->SetPiezoEnabled(true);
            
            piezo_cell->SetStretchParameters(0.019, 0.006, 1000.0, 0.0);
            
            piezo_cell->SetPiezoConductances(mPiezoGNa, mPiezoGK, mPiezoGCa);
            piezo_cell->SetPiezoParameters(mPiezoScaleChronic, mLambdaHalf, mKLambda);
        }

        return p_cell;
    }
};

class TestPiezoActivationMonodomain : public CxxTest::TestSuite
{
public:
    void TestPiezoActivation()
    {
        double wNa = 1.0, wK = 0.93, wCa = 0.28;
        double s = wNa + wK + wCa;
        double g_total = 1.6e-3;
        double gNa = wNa/s * g_total;
        double gK = wK/s * g_total;
        double gCa = wCa/s * g_total;
    
        OutputFileHandler handler("BN5001_Experiments/PiezoActivationMonodomain", false);
        
        out_stream p_metrics_file = handler.OpenOutputFile("PiezoActivationMonodomain_metrics.txt");
        *p_metrics_file << "Test_Case\tAPD90_ms\tUpstroke_Velocity_mV_ms\tPeak_Potential_mV\tResting_Potential_mV\tEADs\n";
        
        DistributedTetrahedralMesh<2,2> mesh;
        mesh.ConstructRegularSlabMesh(0.02, 0.1, 0.1);
        
        std::cout << "\nPiezo enabled" << std::endl;
        runTest("Piezo_Enabled", gNa, gK, gCa, 1.0, 0.042, 0.010, &mesh, p_metrics_file);
        
        std::cout << "\nPiezo disabled" << std::endl;
        runTest("Piezo_Disabled", 0.0, 0.0, 0.0, 1.0, 0.042, 0.010, &mesh, p_metrics_file);

        p_metrics_file->close();
        
    }

private:
    void runTest(const std::string& test_name, double gNa, double gK, double gCa, 
                     double scale_chronic, double lambda_half, double k_lambda, 
                     DistributedTetrahedralMesh<2,2>* mesh, out_stream p_metrics_file)
    {
        try
        {
            PiezoActivationCellFactory cell_factory(scale_chronic, lambda_half, k_lambda, gNa, gK, gCa);
            
            MonodomainProblem<2> monodomain_problem(&cell_factory);
            monodomain_problem.SetMesh(mesh);
            
            monodomain_problem.Initialise();
            
            HeartConfig::Instance()->SetOdePdeAndPrintingTimeSteps(0.01, 0.01, 0.1);
            HeartConfig::Instance()->SetSimulationDuration(5000.0);
            
            std::string output_dir = "BN5001_Experiments/PiezoActivationMonodomain/" + test_name;
            HeartConfig::Instance()->SetOutputDirectory(output_dir);
            HeartConfig::Instance()->SetOutputFilenamePrefix("PiezoActivationMonodomain");
            
            HeartConfig::Instance()->SetIntracellularConductivities(Create_c_vector(1.75, 0.19));
            // HeartConfig::Instance()->SetExtracellularConductivities(Create_c_vector(6.2, 2.4));
            
            HeartConfig::Instance()->SetSurfaceAreaToVolumeRatio(1400); // 1/cm
            HeartConfig::Instance()->SetCapacitance(1.0);               // uF/cm²
            
            HeartConfig::Instance()->SetVisualizeWithMeshalyzer(true);
            HeartConfig::Instance()->SetVisualizeWithCmgui(true);
            HeartConfig::Instance()->SetVisualizeWithVtk(true);
            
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
            
            std::cout << "APD90 = " << apd90 << " ms, Upstroke velocity = " 
                      << max_upstroke_velocity << " mV/ms, Peak = " << peak_potential 
                      << " mV, Resting = " << resting_potential << " mV, EADs = " << (has_eads ? "Yes" : "No") << std::endl;
            
            *p_metrics_file << test_name << "\t" << apd90 << "\t" << max_upstroke_velocity << "\t" 
                           << peak_potential << "\t" << resting_potential << "\t" 
                           << (has_eads ? "Yes" : "No") << "\n";
        }
        catch (const Exception& e)
        {
            std::cout << "Error in " << test_name << ": " << e.GetMessage() << std::endl;
            *p_metrics_file << test_name << "\tERROR\tERROR\tERROR\tERROR\tERROR\tERROR\n";
        }
    }
};

#endif /*PIEZOACTIVATIONMONODOMAIN_HPP_*/
