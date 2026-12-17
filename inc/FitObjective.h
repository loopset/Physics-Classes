#ifndef FitObjective_h
#define FitObjective_h

#include "Math/IFunction.h"

#include "FitData.h"
#include "FitGlobals.h"
#include "FitModel.h"

#include <memory>
#include <vector>

namespace Fitters
{
class Objective : public ROOT::Math::IBaseFunctionMultiDimTempl<double>
{
private:
    // Pointer to model
    std::shared_ptr<Model> fModel;
    // Pointer to data
    std::shared_ptr<Data> fData;
    // Use integral on bin or not
    bool fUseDivisions {};
    // N of division on bin
    int fNdiv {20};
    // Use built-in ROOT integrator
    bool fUseIntegral {};
    // Use log-likelihood instead of chi2 for minimization goal
    // Managed through global variable. Default is false
    bool fUseLogLikelihood {Fitters::GetIsLogL()};
    // Cache of bin-averaged unit-amplitude shapes per component (only with fUseDivisions)
    // Each shape is recomputed only when its shape parameters (mean, sigma, gamma) change
    struct Component
    {
        char type {};              // 'g' (gaus), 'v' (voigt) or 'p' (phase space)
        int idx {};                // index within its type
        int ampIdx {};             // index of amplitude in full parameter array
        int shapeIdx {};           // index of first shape parameter in full parameter array
        int nShape {};             // number of shape parameters (0 for phase space)
        std::vector<double> shape; // bin-averaged shape, size = number of bins
        std::vector<double> last;  // shape parameters used to compute current shape
        bool valid {false};
    };
    mutable std::vector<Component> fComps {}; // mutable because we want to cache shapes even in const methods (DoEval)
    mutable std::vector<double> fYFit {};
    bool fUseCache {true};

public:
    Objective() = default;
    Objective(const std::shared_ptr<Data>& data, const std::shared_ptr<Model>& model) : fData(data), fModel(model) {}
    Objective(const Data& data, const Model& model)
        : fData(std::make_shared<Data>(data)),
          fModel(std::shared_ptr<Model>(dynamic_cast<Model*>(model.Clone())))
    {
    }
    ~Objective() override = default;

    // Override methods
    unsigned int NDim() const override { return fModel->NPar(); }
    Objective* Clone() const override { return new Objective {fData, fModel}; }

    // Getters
    std::shared_ptr<Data> GetData() const { return fData; }
    std::shared_ptr<Model> GetModel() const { return fModel; }
    bool GetUseIntegral() const { return fUseIntegral; }
    bool GetUseDivisions() const { return fUseDivisions; }
    int GetNdiv() const { return fNdiv; }
    bool GetUseCache() const { return fUseCache; }

    // Setters
    void SetUseIntegral(bool use) { fUseIntegral = use; }
    void SetUseDivisions(bool use) { fUseDivisions = use; }
    void SetNdiv(int div)
    {
        fNdiv = div;
        fComps.clear(); // invalidate cache
    }
    void SetUseCache(bool use) { fUseCache = use; }

    // Others
    void Print() const;

private:
    double DoEval(const double* p) const override;
    double DoEvalChi2(const double* p) const;
    double DoEvalLogLikelihood(const double* p) const;
    double DoEvalPoissonNLL(double nobs, double nfit) const;

    double DoEvalWithIntegral(int i, const double* p) const;
    double DoEvalWithDivisions(double x, const double* p) const;
    double DoEvalSigma(double nexp, double nfit) const;
    // Cache helpers
    void InitCache() const;
    void UpdateYFit(const double* p) const;
};
} // namespace Fitters

#endif // !FitObjective_h
