#ifndef TESTPIEZOACTIVATIONELECTROMECHANICS_HPP_
#define TESTPIEZOACTIVATIONELECTROMECHANICS_HPP_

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

class PiezoActivationElectromechanicsCellFactory : public AbstractCardiacCellFactory<2>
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
    PiezoActivationElectromechanicsCellFactory(double piezo_scale = 1.0, double lambda_half = 0.042, double k_lambda = 0.010,
                                                 double g_Na = 0.0, double g_K = 0.0, double g_Ca = 0.0)
        : AbstractCardiacCellFactory<2>(),
          mpStimulus(new RegularStimulus(-5e5, 0.5, 400.0, 0.0)),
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
        double y = pNode->rGetLocation()[1];
        boost::shared_ptr<AbstractStimulusFunction> stimulus;
        if (x < 0.05 && y < 0.05)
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
            piezo_cell->SetAlphaIKs(1.0);
            piezo_cell->SetPiezoEnabled(true);
            
            piezo_cell->SetPiezoConductances(mPiezoGNa, mPiezoGK, mPiezoGCa);
            piezo_cell->SetPiezoParameters(mPiezoScaleChronic, mLambdaHalf, mKLambda);
        }

        return p_cell;
    }
};

class TestPiezoActivationElectromechanics : public CxxTest::TestSuite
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
        
        OutputFileHandler handler("BN5001_Experiments/PiezoActivationElectromechanics", false);
        
        PiezoActivationElectromechanicsCellFactory cell_factory(1.0, 0.042, 0.010, gNa, gK, gCa);
        
        TetrahedralMesh<2,2> electrics_mesh;
        electrics_mesh.ConstructRegularSlabMesh(0.02/*stepsize*/, 0.1/*length*/, 0.1/*width*/);

        QuadraticMesh<2> mechanics_mesh;
        mechanics_mesh.ConstructRegularSlabMesh(0.05, 0.1, 0.1);

        HeartConfig::Instance()->SetSimulationDuration(1500.0); 
        
        HeartConfig::Instance()->SetOdePdeAndPrintingTimeSteps(0.01, 0.01, 1.0);
        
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
        problem_defn.SetMechanicsSolveTimestep(1.0);
        
        problem_defn.SetDeformationAffectsElectrophysiology(false /*deformation affects conductivity*/, 
                                                             true  /*deformation affects cell models*/);

        CardiacElectroMechanicsProblem<2,1> problem(INCOMPRESSIBLE,
                                                    MONODOMAIN,
                                                    &electrics_mesh,
                                                    &mechanics_mesh,
                                                    &cell_factory,
                                                    &problem_defn,
                                                    "BN5001_Experiments/PiezoActivationElectromechanics");
                
        problem.Solve();

        try
        {
            std::string electrics_output_dir = "BN5001_Experiments/PiezoActivationElectromechanics/electrics";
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
            
            out_stream p_metrics_file = handler.OpenOutputFile("PiezoActivationElectromechanics_metrics.txt");
            *p_metrics_file << "Node_Index\tAPD90_ms\tUpstroke_Velocity_mV_ms\tPeak_Potential_mV\tResting_Potential_mV\tEADs\n";
            *p_metrics_file << node0 << "\t" << apd90_node0 << "\t" << max_upstroke_velocity_node0 << "\t" 
                           << peak_potential_node0 << "\t" << resting_potential_node0 << "\t" 
                           << (has_eads_node0 ? "Yes" : "No") << "\n";
            *p_metrics_file << node1 << "\t" << apd90_node1 << "\t" << max_upstroke_velocity_node1 << "\t" 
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

#endif /*TESTPIEZOACTIVATIONELECTROMECHANICS_HPP_*/


