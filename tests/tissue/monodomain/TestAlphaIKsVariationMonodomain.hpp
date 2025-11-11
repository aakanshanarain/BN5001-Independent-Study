#ifndef TESTALPHAIKSVARIATIONMONODOMAIN_HPP_
#define TESTALPHAIKSVARIATIONMONODOMAIN_HPP_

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

class AlphaIKsVaryingCellFactory : public AbstractCardiacCellFactory<2>
{
private:
    boost::shared_ptr<RegularStimulus> mpStimulus;
    double mAlphaIKs;

public:
    AlphaIKsVaryingCellFactory(double alpha_IKs = 1.0)
        : AbstractCardiacCellFactory<2>(),
          mpStimulus(new RegularStimulus(-5e5, 0.5, 1000.0, 0.0)),
          mAlphaIKs(alpha_IKs)
    {
    }

    void SetAlphaIKs(double alpha_IKs)
    {
        mAlphaIKs = alpha_IKs;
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
            piezo_cell->SetAlphaIKs(mAlphaIKs);
            piezo_cell->SetPiezoEnabled(false);
        }

        return p_cell;
    }
};

class TestAlphaIKsVariationMonodomain : public CxxTest::TestSuite
{
public:
    void TestAlphaIKsVariation()
    {
        std::vector<double> alphas = {1.0, 0.7, 0.5, 0.35};
        OutputFileHandler handler("BN5001_Experiments/AlphaIKsVariationMonodomain", false);
        out_stream p_metrics_file = handler.OpenOutputFile("AlphaIKsVariationMonodomain_metrics.txt");
        *p_metrics_file << "Alpha_IKs\tNode_Index\tAPD90_ms\tUpstroke_Velocity_mV_ms\tPeak_Potential_mV\tResting_Potential_mV\tEADs\n";
        
        DistributedTetrahedralMesh<2,2> mesh;
        mesh.ConstructRegularSlabMesh(0.02, 0.1, 0.1);
        
        HeartConfig::Instance()->SetOdePdeAndPrintingTimeSteps(0.01, 0.01, 0.1);
        HeartConfig::Instance()->SetSimulationDuration(1500.0);
        
        HeartConfig::Instance()->SetIntracellularConductivities(Create_c_vector(1.75, 0.19));
        // HeartConfig::Instance()->SetExtracellularConductivities(Create_c_vector(6.2, 2.4));
        
        HeartConfig::Instance()->SetSurfaceAreaToVolumeRatio(1400); // 1/cm
        HeartConfig::Instance()->SetCapacitance(1.0);               // uF/cm²
        
        HeartConfig::Instance()->SetVisualizeWithMeshalyzer(true);
        HeartConfig::Instance()->SetVisualizeWithCmgui(true);
        HeartConfig::Instance()->SetVisualizeWithVtk(true);
        
        for (double alpha : alphas)
        {
            std::cout << "Testing alpha_IKs = " << alpha << std::endl;

            AlphaIKsVaryingCellFactory cell_factory(alpha);
            MonodomainProblem<2> monodomain_problem(&cell_factory);
            monodomain_problem.SetMesh(&mesh);
            
            monodomain_problem.Initialise();
            
            std::string output_dir = "BN5001_Experiments/AlphaIKsVariation_Monodomain/alpha" + std::to_string(alpha);
            HeartConfig::Instance()->SetOutputDirectory(output_dir);
            HeartConfig::Instance()->SetOutputFilenamePrefix("alpha_IKs_variation_monodomain");
            
            monodomain_problem.Solve();
            
            Hdf5DataReader data_reader = monodomain_problem.GetDataReader();
            PropagationPropertiesCalculator ppc(&data_reader);
            
            std::vector<double> times = data_reader.GetUnlimitedDimensionValues();
            std::vector<double> voltages_node0 = data_reader.GetVariableOverTime("V", 0);
            std::vector<double> voltages_node1 = data_reader.GetVariableOverTime("V", 1);
            
            CellProperties cell_props_node0(voltages_node0, times);
            CellProperties cell_props_node1(voltages_node1, times);
            
            double apd90_node0 = cell_props_node0.GetLastActionPotentialDuration(90.0);
            double apd90_node1 = cell_props_node1.GetLastActionPotentialDuration(90.0);
            
            std::vector<double> upstroke_velocities_node0 = cell_props_node0.GetMaxUpstrokeVelocities();
            std::vector<double> upstroke_velocities_node1 = cell_props_node1.GetMaxUpstrokeVelocities();
            double max_upstroke_velocity_node0 = upstroke_velocities_node0.empty() ? 0.0 : upstroke_velocities_node0.back();
            double max_upstroke_velocity_node1 = upstroke_velocities_node1.empty() ? 0.0 : upstroke_velocities_node1.back();
            
            double peak_potential_node0 = cell_props_node0.GetLastPeakPotential();
            double peak_potential_node1 = cell_props_node1.GetLastPeakPotential();
            
            double resting_potential_node0 = cell_props_node0.GetLastRestingPotential();
            double resting_potential_node1 = cell_props_node1.GetLastRestingPotential();
            
            std::vector<unsigned> above_threshold_depols_node0 = cell_props_node0.GetNumberOfAboveThresholdDepolarisationsForAllAps();
            bool has_eads_node0 = false;
            if (!above_threshold_depols_node0.empty())
            {
                has_eads_node0 = above_threshold_depols_node0.back() > 1;
            }
            
            std::cout << "\nAlpha = " << alpha << " - Node 0 (stimulated region):" << std::endl;
            std::cout << "  APD90 = " << apd90_node0 << " ms" << std::endl;
            std::cout << "  Upstroke velocity = " << max_upstroke_velocity_node0 << " mV/ms" << std::endl;
            std::cout << "  Peak potential = " << peak_potential_node0 << " mV" << std::endl;
            std::cout << "  Resting potential = " << resting_potential_node0 << " mV" << std::endl;
            std::cout << "  EADs = " << (has_eads_node0 ? "Yes" : "No") << std::endl;
            
            std::cout << "\nAlpha = " << alpha << " - Last node:" << std::endl;
            std::cout << "  APD90 = " << apd90_node1 << " ms" << std::endl;
            std::cout << "  Upstroke velocity = " << max_upstroke_velocity_node1 << " mV/ms" << std::endl;
            std::cout << "  Peak potential = " << peak_potential_node1 << " mV" << std::endl;
            std::cout << "  Resting potential = " << resting_potential_node1 << " mV" << std::endl;
            
            *p_metrics_file << alpha << "\t" << 0 << "\t" << apd90_node0 << "\t" << max_upstroke_velocity_node0 << "\t" 
                           << peak_potential_node0 << "\t" << resting_potential_node0 << "\t" 
                           << "\t" << (has_eads_node0 ? "Yes" : "No") << "\n";
            *p_metrics_file << alpha << "\t" << 1 << "\t" << apd90_node1 << "\t" << max_upstroke_velocity_node1 << "\t" 
                           << peak_potential_node1 << "\t" << resting_potential_node1 << "\t" << "-" 
                           << "\t" << "-\n";
        }
        
        p_metrics_file->close();
    }
};

#endif /*TESTALPHAIKSVARIATIONMONODOMAIN_HPP_*/        
