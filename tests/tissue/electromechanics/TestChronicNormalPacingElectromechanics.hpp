#ifndef CHRONICNORMALPACINGELECTROMECHANICS_HPP_
#define CHRONICNORMALPACINGELECTROMECHANICS_HPP_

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
#include <vector>
#include <string>
#include <sstream>
#include <iomanip>

class ChronicNormalPacingElectromechanicsCellFactory : public AbstractCardiacCellFactory<2>
{
private:
    boost::shared_ptr<RegularStimulus> mpStimulus;
    double mAlphaIKs;
    bool mPiezoEnabled;
    double mPiezoScaleChronic;
    double mLambdaHalf;
    double mKLambda;
    double mPiezoGNa;
    double mPiezoGK;
    double mPiezoGCa;
    double mBCL;

public:
    ChronicNormalPacingElectromechanicsCellFactory(double alpha_IKs = 0.35, bool piezo_enabled = true,
                                                   double piezo_scale = 1.0, double lambda_half = 0.021, double k_lambda = 0.010,
                                                   double g_Na = 0.0, double g_K = 0.0, double g_Ca = 0.0,
                                                   double BCL = 1000.0)
        : AbstractCardiacCellFactory<2>(),
          mpStimulus(new RegularStimulus(-5e5, 0.5, BCL, 0.0)),
          mAlphaIKs(alpha_IKs),
          mPiezoEnabled(piezo_enabled),
          mPiezoScaleChronic(piezo_scale),
          mLambdaHalf(lambda_half),
          mKLambda(k_lambda),
          mPiezoGNa(g_Na),
          mPiezoGK(g_K),
          mPiezoGCa(g_Ca),
          mBCL(BCL)
    {
    }

    void SetAlphaIKs(double alpha_IKs) { 
        mAlphaIKs = alpha_IKs; 
    }
    void SetPiezoEnabled(bool piezo_enabled) { 
        mPiezoEnabled = piezo_enabled; 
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
        if (x < 0.15 && y < 0.1)
            stimulus = mpStimulus;
        else
            stimulus = boost::shared_ptr<RegularStimulus>(new RegularStimulus(0.0, 0.0, mBCL, 0.0));

        AbstractCardiacCellInterface* p_cell =
            new CellTwoHitMechanism2025WithSacFromCellMLCvode(mpSolver, stimulus);

        auto* piezo_cell = dynamic_cast<CellTwoHitMechanism2025WithSacFromCellMLCvode*>(p_cell);
        if (piezo_cell)
        {
            piezo_cell->SetAlphaIKs(mAlphaIKs);
            piezo_cell->SetPiezoEnabled(mPiezoEnabled);
            piezo_cell->SetPiezoConductances(mPiezoGNa, mPiezoGK, mPiezoGCa);
            piezo_cell->SetPiezoParameters(mPiezoScaleChronic, mLambdaHalf, mKLambda);
        }

        return p_cell;
    }
};

class TestChronicNormalPacingElectromechanics : public CxxTest::TestSuite
{
public:
    void TestChronicNormalPacing()
    {
        double wNa = 1.0, wK = 0.20, wCa = 0.80;
        double s = wNa + wK + wCa;
        double g_total = 8.0e-3;
        double gNa = wNa / s * g_total;
        double gK = wK / s * g_total;
        double gCa = wCa / s * g_total;

        double BCL = 1000.0;
        double alpha_IKs = 0.5;
        double piezo_scale_chronic = 1.0;
        double lambda_half = 0.021;
        double k_lambda = 0.010;

        std::ostringstream alpha_str;
        alpha_str << std::fixed << std::setprecision(2) << alpha_IKs;
        std::string alpha_prefix = "alphaIKs_" + alpha_str.str();

        std::string base_output_dir = "BN5001_Experiments/" + alpha_prefix + "_ChronicNormalPacingElectromechanics";
        OutputFileHandler handler(base_output_dir, false);

        ChronicNormalPacingElectromechanicsCellFactory cell_factory(alpha_IKs, true,
                                                                    piezo_scale_chronic, lambda_half, k_lambda,
                                                                    gNa, gK, gCa, BCL);

        TetrahedralMesh<2, 2> electrics_mesh;
        electrics_mesh.ConstructRegularSlabMesh(0.02, 0.3, 0.2);

        QuadraticMesh<2> mechanics_mesh;
        mechanics_mesh.ConstructRegularSlabMesh(0.05, 0.3, 0.2);

        HeartConfig::Instance()->SetSimulationDuration(5000.0);
        HeartConfig::Instance()->SetOdePdeAndPrintingTimeSteps(0.01, 0.01, 1.0);
        HeartConfig::Instance()->SetSurfaceAreaToVolumeRatio(1400);
        HeartConfig::Instance()->SetCapacitance(1.0);
        HeartConfig::Instance()->SetVisualizeWithVtk(true);

        std::vector<unsigned> fixed_nodes =
            NonlinearElasticityTools<2>::GetNodesByComponentValue(mechanics_mesh, 0, 0.0);

        ElectroMechanicsProblemDefinition<2> problem_defn(mechanics_mesh);
        problem_defn.SetContractionModel(KERCHOFFS2003, 0.01);
        problem_defn.SetUseDefaultCardiacMaterialLaw(INCOMPRESSIBLE);
        problem_defn.SetZeroDisplacementNodes(fixed_nodes);
        problem_defn.SetMechanicsSolveTimestep(1.0);
        problem_defn.SetDeformationAffectsElectrophysiology(false, true); // deformation affects conductivity, cell model
        // problem_defn.SetDeformationAffectsElectrophysiology(true, true);

        CardiacElectroMechanicsProblem<2, 1> problem(INCOMPRESSIBLE, MONODOMAIN,
                                                     &electrics_mesh, &mechanics_mesh,
                                                     &cell_factory, &problem_defn,
                                                     base_output_dir);

        problem.Solve();

        try
        {
            std::string electrics_output_dir = base_output_dir + "/electrics";
            Hdf5DataReader data_reader(electrics_output_dir, "voltage");
            std::vector<double> times = data_reader.GetUnlimitedDimensionValues();
            unsigned num_nodes = data_reader.GetNumberOfRows();

            std::vector<std::vector<double>> all_voltage_traces =
                data_reader.GetVariableOverTimeOverMultipleNodes("V", 0, num_nodes);

            std::vector<std::string> available_vars = data_reader.GetVariableNames();
            std::string ca_var_name = "";
            std::vector<std::string> ca_candidates = {"Ca_i", "calcium_i", "Ca", "calcium"};
            for (const auto& c : ca_candidates)
                if (std::find(available_vars.begin(), available_vars.end(), c) != available_vars.end())
                {
                    ca_var_name = c;
                    break;
                }

            std::vector<std::vector<double>> all_calcium_traces;
            if (!ca_var_name.empty())
                all_calcium_traces = data_reader.GetVariableOverTimeOverMultipleNodes(ca_var_name, 0, num_nodes);

            std::string trace_filename = alpha_prefix + "_chronic_normal_pacing_electromechanics_traces.csv";
            out_stream p_traces_file = handler.OpenOutputFile(trace_filename);

            *p_traces_file << "Time_ms";
            for (unsigned node_idx = 0; node_idx < num_nodes; node_idx++)
                *p_traces_file << "\tV_Node" << node_idx << "_mV";
            if (!ca_var_name.empty())
                for (unsigned node_idx = 0; node_idx < num_nodes; node_idx++)
                    *p_traces_file << "\tCa_Node" << node_idx << "_mM";
            *p_traces_file << "\n";

            for (size_t t = 0; t < times.size(); t++)
            {
                *p_traces_file << times[t];
                for (unsigned node_idx = 0; node_idx < num_nodes; node_idx++)
                    *p_traces_file << "\t" << all_voltage_traces[node_idx][t];
                if (!ca_var_name.empty())
                    for (unsigned node_idx = 0; node_idx < num_nodes; node_idx++)
                        *p_traces_file << "\t" << all_calcium_traces[node_idx][t];
                *p_traces_file << "\n";
            }

            std::string metrics_filename = alpha_prefix + "_chronic_normal_pacing_electromechanics_metrics.csv";
            out_stream p_metrics_file = handler.OpenOutputFile(metrics_filename);
            *p_metrics_file << "Node_Index\tAPD90_ms\tUpstroke_Velocity_mV_ms\tPeak_Potential_mV\tResting_Potential_mV\tEADs\n";

            for (unsigned node_idx = 0; node_idx < num_nodes; node_idx++)
            {
                try
                {
                    CellProperties props(all_voltage_traces[node_idx], times);
                    double apd90 = props.GetLastActionPotentialDuration(90.0);
                    auto ups = props.GetMaxUpstrokeVelocities();
                    double upstroke = ups.empty() ? 0.0 : ups.back();
                    double peak = props.GetLastPeakPotential();
                    double rest = props.GetLastRestingPotential();
                    auto depols = props.GetNumberOfAboveThresholdDepolarisationsForAllAps();
                    bool eads = !depols.empty() && depols.back() > 1;

                    *p_metrics_file << node_idx << "\t" << apd90 << "\t" << upstroke
                                    << "\t" << peak << "\t" << rest << "\t" << (eads ? "Yes" : "No") << "\n";
                }
                catch (...)
                {
                    *p_metrics_file << node_idx << "\tNaN\tNaN\tNaN\tNaN\tError\n";
                }
            }
        }
        catch (const Exception& e)
        {
            std::cerr << e.GetMessage() << std::endl;
        }
    }
};

#endif /*TESTCHRONICNORMALPACINGELECTROMECHANICS_HPP_*/
