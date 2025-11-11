#ifdef CHASTE_CVODE
#ifndef CELLTWOHTMECHANISM2025WITHSACFROMCELLMLCVODE_HPP_
#define CELLTWOHTMECHANISM2025WITHSACFROMCELLMLCVODE_HPP_

#include "ChasteSerialization.hpp"
#include <boost/serialization/base_object.hpp>
#include "AbstractStimulusFunction.hpp"
#include "AbstractCvodeCell.hpp"

class CellTwoHitMechanism2025WithSacFromCellMLCvode : public AbstractCvodeCell
{
    friend class boost::serialization::access;
    /**
     * Checkpointing.
     * @param archive
     * @param version
     */
    template<class Archive>
    void serialize(Archive & archive, const unsigned int version)
    {
        archive & mStretch;
        archive & boost::serialization::base_object<AbstractCvodeCell >(*this);
    }

    //
    // Settable parameters and readable variables
    //


private:
const bool is_concentration[19] = {false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false};
const bool is_probability[19] = {false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false, false};

            double alpha_iKs;
            bool mPiezoEnabled;
            double mCurrentTime;
    
    double mPiezoScaleChronic;
    double mPiezoLambdaHalf;
    double mPiezoKLambda;
    double mPiezoGNa;
    double mPiezoGK;
    double mPiezoGCa;

    double mStretch;
    
public:

    boost::shared_ptr<RegularStimulus> UseCellMLDefaultStimulus();
    CellTwoHitMechanism2025WithSacFromCellMLCvode(boost::shared_ptr<AbstractIvpOdeSolver> pOdeSolver /* unused; should be empty */, boost::shared_ptr<AbstractStimulusFunction> pIntracellularStimulus);
    ~CellTwoHitMechanism2025WithSacFromCellMLCvode();
    void VerifyStateVariables();
    double GetIIonic(const std::vector<double>* pStateVariables=NULL);
    void EvaluateYDerivatives(double var_chaste_interface__environment__time, const N_Vector rY, N_Vector rDY);
    N_Vector ComputeDerivedQuantities(double var_chaste_interface__environment__time, const N_Vector & rY);
    void EvaluateAnalyticJacobian(double var_chaste_interface__environment__time, N_Vector rY, N_Vector rDY, CHASTE_CVODE_DENSE_MATRIX rJacobian, N_Vector rTmp1, N_Vector rTmp2, N_Vector rTmp3);
    
    void SetAlphaIKs(double alpha);
    void SetPiezoEnabled(bool enabled);
    
    // Piezo current methods
    void SetPiezoParameters(double scale_chronic, double lambda_half, double k_lambda);
    void SetPiezoConductances(double g_Na, double g_K, double g_Ca);
    
 
    void SetStretch(double stretch)
    {
        assert(stretch > 0.0);
        mStretch = stretch;
    }

    /**
     *  @return the stretch (from mechanics if set, otherwise 1.0)
     */
    double GetStretch()
    {
        return mStretch;
    }
    
    /**
     * Get the intracellular calcium concentration
     *
     * @return the intracellular calcium concentration
     */
    double GetIntracellularCalciumConcentration();
};

// Needs to be included last
#include "SerializationExportWrapper.hpp"
CHASTE_CLASS_EXPORT(CellTwoHitMechanism2025WithSacFromCellMLCvode)

namespace boost
{
    namespace serialization
    {
        template<class Archive>
        inline void save_construct_data(
            Archive & ar, const CellTwoHitMechanism2025WithSacFromCellMLCvode * t, const unsigned int fileVersion)
        {
            const boost::shared_ptr<AbstractIvpOdeSolver> p_solver = t->GetSolver();
            const boost::shared_ptr<AbstractStimulusFunction> p_stimulus = t->GetStimulusFunction();
            ar << p_solver;
            ar << p_stimulus;
        }

        template<class Archive>
        inline void load_construct_data(
            Archive & ar, CellTwoHitMechanism2025WithSacFromCellMLCvode * t, const unsigned int fileVersion)
        {
            boost::shared_ptr<AbstractIvpOdeSolver> p_solver;
            boost::shared_ptr<AbstractStimulusFunction> p_stimulus;
            ar >> p_solver;
            ar >> p_stimulus;
            ::new(t)CellTwoHitMechanism2025WithSacFromCellMLCvode(p_solver, p_stimulus);
        }

    }

}

#endif // CELLTWOHTMECHANISM2025WITHSACFROMCELLMLCVODE_HPP_
#endif // CHASTE_CVODE

