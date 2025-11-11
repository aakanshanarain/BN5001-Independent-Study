#ifndef TESTALPHAIKSVARIATIONELECTROMECHANICS_HPP_
#define TESTALPHAIKSVARIATIONELECTROMECHANICS_HPP_

#include <cxxtest/TestSuite.h>
#include "PetscSetupAndFinalize.hpp"
#include "CardiacElectroMechanicsProblem.hpp"
#include "ElectroMechanicsProblemDefinition.hpp"
#include "NonlinearElasticityTools.hpp"
#include "TwoHitMechanism2025WithSac.hpp"
#include "AbstractCardiacCellFactory.hpp"
#include "RegularStimulus.hpp"
#include "SimpleStimulus.hpp"
#include "TetrahedralMesh.hpp"
#include "QuadraticMesh.hpp"
#include "HeartConfig.hpp"
#include "OutputFileHandler.hpp"
#include "Hdf5DataReader.hpp"
#include "CellProperties.hpp"
#include "PropagationPropertiesCalculator.hpp"
#include <vector>
#include <string>
#include <sstream>

class AlphaIKsVaryingElectromechanicsCellFactory : public AbstractCardiacCellFactory<2>
{
private:
    boost::shared_ptr<RegularStimulus> mpStimulus;
    double mAlphaIKs;

public:
    AlphaIKsVaryingElectromechanicsCellFactory(double alpha_IKs = 1.0)
        : AbstractCardiacCellFactory<2>(),
          mpStimulus(new RegularStimulus(-5e5, 0.5, 400.0, 0.0)),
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
            new CellTwoHitMechanism2025WithSacFromCellMLCvode(mpSolver, stimulus);

        CellTwoHitMechanism2025WithSacFromCellMLCvode* piezo_cell = 
            dynamic_cast<CellTwoHitMechanism2025WithSacFromCellMLCvode*>(p_cell);
        
        if (piezo_cell)
        {
            piezo_cell->SetAlphaIKs(mAlphaIKs);
            piezo_cell->SetPiezoEnabled(false);
        }

        return p_cell;
    }
};

class AlphaIKsVariationElectroMechanics : public CxxTest::TestSuite
{
public:
    void TestAlphaIKsVariation()
    {
        double alpha_IKs = 1.0;
    
        OutputFileHandler handler("BN5001_Experiments/AlphaIKsVariationElectroMechanics", false);
        AlphaIKsVaryingElectromechanicsCellFactory cell_factory(alpha_IKs);
        
        TetrahedralMesh<2,2> electrics_mesh;
        electrics_mesh.ConstructRegularSlabMesh(0.02/*stepsize*/, 0.1/*length*/, 0.1/*width*/);

        QuadraticMesh<2> mechanics_mesh;
        mechanics_mesh.ConstructRegularSlabMesh(0.05, 0.1, 0.1);

        HeartConfig::Instance()->SetSimulationDuration(1500.0);
        HeartConfig::Instance()->SetOdePdeAndPrintingTimeSteps(0.01, 0.01, 0.1);
        
        HeartConfig::Instance()->SetIntracellularConductivities(Create_c_vector(1.75, 0.19));
        // HeartConfig::Instance()->SetExtracellularConductivities(Create_c_vector(6.2, 2.4));
        
        HeartConfig::Instance()->SetSurfaceAreaToVolumeRatio(1400); // 1/cm
        HeartConfig::Instance()->SetCapacitance(1.0);               // uF/cm²
        
        HeartConfig::Instance()->SetVisualizeWithVtk(true);
        
        std::vector<unsigned> fixed_nodes
            = NonlinearElasticityTools<2>::GetNodesByComponentValue(mechanics_mesh, 0, 0.0);

        ElectroMechanicsProblemDefinition<2> problem_defn(mechanics_mesh);
        problem_defn.SetContractionModel(KERCHOFFS2003, 0.01/*contraction model ODE timestep*/);
        problem_defn.SetUseDefaultCardiacMaterialLaw(INCOMPRESSIBLE);
        problem_defn.SetZeroDisplacementNodes(fixed_nodes);
        problem_defn.SetMechanicsSolveTimestep(1.0); // Solve mechanics every 1 ms
        
        problem_defn.SetDeformationAffectsElectrophysiology(false /*deformation affects conductivity*/, 
                                                             true  /*deformation affects cell models*/);

        CardiacElectroMechanicsProblem<2,1> problem(INCOMPRESSIBLE,
                                                    MONODOMAIN,
                                                    &electrics_mesh,
                                                    &mechanics_mesh,
                                                    &cell_factory,
                                                    &problem_defn,
                                                    "BN5001_Experiments/AlphaIKsVariationElectroMechanics");
        problem.Solve();
        
        try
        {
            std::string electrics_output_dir = "BN5001_Experiments/AlphaIKsVariationElectroMechanics/electrics";
            Hdf5DataReader data_reader(electrics_output_dir, "voltage");
            PropagationPropertiesCalculator ppc(&data_reader);
            
            std::vector<double> times = data_reader.GetUnlimitedDimensionValues();
            
            unsigned node0 = 0;
            unsigned node1 = std::min(10u, static_cast<unsigned>(electrics_mesh.GetNumNodes() - 1));
            
            std::vector<double> voltages_node0 = data_reader.GetVariableOverTime("V", node0);
            std::vector<double> voltages_node1 = data_reader.GetVariableOverTime("V", node1);
            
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
            
            std::cout << "\nNode " << node0 << " (stimulated region) metrics:" << std::endl;
            std::cout << "  APD90 = " << apd90_node0 << " ms" << std::endl;
            std::cout << "  Upstroke velocity = " << max_upstroke_velocity_node0 << " mV/ms" << std::endl;
            std::cout << "  Peak potential = " << peak_potential_node0 << " mV" << std::endl;
            std::cout << "  Resting potential = " << resting_potential_node0 << " mV" << std::endl;
            std::cout << "  EADs = " << (has_eads_node0 ? "Yes" : "No") << std::endl;
            
            std::cout << "\nNode " << node1 << " metrics:" << std::endl;
            std::cout << "  APD90 = " << apd90_node1 << " ms" << std::endl;
            std::cout << "  Upstroke velocity = " << max_upstroke_velocity_node1 << " mV/ms" << std::endl;
            std::cout << "  Peak potential = " << peak_potential_node1 << " mV" << std::endl;
            std::cout << "  Resting potential = " << resting_potential_node1 << " mV" << std::endl;

            out_stream p_metrics_file = handler.OpenOutputFile("AlphaIKsVariationElectroMechanics_metrics.txt");
            *p_metrics_file << "Alpha_IKs\tNode_Index\tAPD90_ms\tUpstroke_Velocity_mV_ms\tPeak_Potential_mV\tResting_Potential_mV\tEADs\n";
            *p_metrics_file << alpha_IKs << "\t" << node0 << "\t" << apd90_node0 << "\t" << max_upstroke_velocity_node0 << "\t" 
                           << peak_potential_node0 << "\t" << resting_potential_node0 << "\t" 
                            << "\t" << (has_eads_node0 ? "Yes" : "No") << "\n";
            *p_metrics_file << alpha_IKs << "\t" << node1 << "\t" << apd90_node1 << "\t" << max_upstroke_velocity_node1 << "\t" 
                           << peak_potential_node1 << "\t" << resting_potential_node1 << "\t" 
                           << "-" << "\t" << "-\n";
            p_metrics_file->close();
        }
        catch (const Exception& e)
        {
            std::cout << e.GetMessage() << std::endl;
        }
    }
};

#endif /*TESTALPHAIKSVARIATIONELECTROMECHANICS_HPP_*/

