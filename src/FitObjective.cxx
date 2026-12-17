#include "FitObjective.h"

#include "TMath.h"

#include "Fit/FitUtil.h"

#include "PhysColors.h"

#include <ios>
#include <iostream>

double Fitters::Objective::DoEvalSigma(double nexp, double nfit) const
{
    double sigma {};
    if(nexp == 0)
        sigma = 1.84;
    if(nexp == 1 && nfit <= 1)
        sigma = 0.827;
    if(nexp == 1 && nfit > 1)
        sigma = 2.3;
    if(nexp == 2 && nfit <= 2)
        sigma = 1.292;
    if(nexp == 2 && nfit > 2)
        sigma = 2.64;
    if(nexp > 2 && (nfit > nexp))
        sigma = TMath::Sqrt(nexp) + 1; // upper limit. see eq.(13) in Some remarks on the error analysis in the case of
                                       // poor statistics, by K.h. Schmidt
    if(nexp > 2 && (nfit <= nexp))
        sigma = TMath::Sqrt(nexp); // lower limit
    return sigma;
}

double Fitters::Objective::DoEval(const double* p) const
{
    // Pre-compute convolution splines if needed (only for voigts with gamma funcs)
    fModel->TriggerConvolution(p, fData->GetXLow(), fData->GetXUp());

    // Fast path: cached bin-averaged shapes per component (recomputed only when they change)
    if(fUseCache && fUseDivisions && !fUseIntegral)
    {
        UpdateYFit(p);
        double res {};
        for(int i = 0, size = fData->GetSize(); i < size; i++)
        {
            auto yexp {fData->GetY(i)};
            auto yfit {fYFit[i]};
            if(fUseLogLikelihood)
                res += DoEvalPoissonNLL(yexp, yfit);
            else
            {
                auto diff {yexp - yfit};
                auto sigma {DoEvalSigma(yexp, yfit)};
                res += (diff / sigma) * (diff / sigma);
            }
        }
        return res;
    }

    // Do chi2 by default, but can be changed to log-likelihood if needed
    return fUseLogLikelihood ? DoEvalLogLikelihood(p) : DoEvalChi2(p);
}

double Fitters::Objective::DoEvalChi2(const double* p) const
{
    double res {};
    for(int i = 0, size = fData->GetSize(); i < size; i++)
    {
        auto x {fData->GetX(i)};
        auto yexp {fData->GetY(i)};
        double yfit {};
        if(fUseIntegral)
            yfit = DoEvalWithIntegral(i, p);
        else if(fUseDivisions)
            yfit = DoEvalWithDivisions(x, p);
        else
            yfit = (*fModel)(&x, p);
        auto diff {yexp - yfit};
        auto sigma {DoEvalSigma(yexp, yfit)};
        res += TMath::Power(diff / sigma, 2);
    }
    return res;
}

double Fitters::Objective::DoEvalLogLikelihood(const double* p) const
{
    double nll {}; // negative log-likelihood, minimization goal
    for(int i = 0, size = fData->GetSize(); i < size; i++)
    {
        auto x {fData->GetX(i)};
        auto nobs {fData->GetY(i)};
        double nfit {};
        if(fUseIntegral)
            nfit = DoEvalWithIntegral(i, p);
        else if(fUseDivisions)
            nfit = DoEvalWithDivisions(x, p);
        else
            nfit = (*fModel)(&x, p);
        nll += DoEvalPoissonNLL(nobs, nfit);
    }
    return nll;
}

double Fitters::Objective::DoEvalPoissonNLL(double nobs, double nfit) const
{
    // Avoid log(0)
    static constexpr double kEpsilon {1e-12};
    if(nfit < kEpsilon)
        nfit = kEpsilon;
    // Baker-Cousins formulation:
    return nfit - nobs * TMath::Log(nfit) + TMath::LnGamma(nobs + 1);
}

double Fitters::Objective::DoEvalWithIntegral(int i, const double* p) const
{
    ROOT::Fit::FitUtil::IntegralEvaluator<> ig {*fModel, p};
    double low {fData->GetXLowEdge(i)};
    double up {fData->GetXUpEdge(i)};
    return ig(&low, &up);
}

double Fitters::Objective::DoEvalWithDivisions(double x, const double* p) const
{
    // Unpack parameters (once per call)
    auto pack = fModel->UnpackParameters(p);
    auto gaus = pack[0];
    auto voigt = pack[1];
    auto phase = pack[2];
    auto cte = pack[3];
    // Define steps
    double start {x - 0.5 * fData->GetBinWidth()};
    double step {fData->GetBinWidth() / fNdiv};
    double sum {};
    for(int i = 0; i < fNdiv; i++)
    {
        // Center of division (index + 0.5)
        double xi {start + (i + 0.5) * step};
        sum += fModel->EvalWithPacks(xi, gaus, voigt, phase, cte);
    }
    // Get mean
    sum /= fNdiv;
    return sum;
}

void Fitters::Objective::InitCache() const
{
    fComps.clear();
    int nbins {static_cast<int>(fData->GetSize())};
    int off {};
    // Same parameter ordering as Model: gaus (3 pars), voigt (4 pars), ps (1 par), cte (hardcoded to 3 and 4 because
    // they are private members of Model)
    for(int g = 0; g < fModel->GetNGauss(); g++, off += 3)
        fComps.push_back({'g', g, off, off + 1, 2, std::vector<double>(nbins), std::vector<double>(2), false});
    for(int v = 0; v < fModel->GetNVoigt(); v++, off += 4)
        fComps.push_back({'v', v, off, off + 1, 3, std::vector<double>(nbins), std::vector<double>(3), false});
    for(int ps = 0; ps < fModel->GetNPS(); ps++, off += 1)
        fComps.push_back({'p', ps, off, off, 0, std::vector<double>(nbins), {}, false});
    fYFit.assign(nbins, 0);
}

void Fitters::Objective::UpdateYFit(const double* p) const
{
    if(fComps.empty())
        InitCache();
    int nbins {static_cast<int>(fData->GetSize())};
    double width {fData->GetBinWidth()};
    double step {width / fNdiv};
    // 1-> Recompute only the shapes whose parameters changed since last call
    for(auto& c : fComps)
    {
        bool changed {!c.valid};
        for(int k = 0; k < c.nShape && !changed; k++)
            changed = (c.last[k] != p[c.shapeIdx + k]);
        if(!changed)
            continue;
        for(int i = 0; i < nbins; i++)
        {
            // Same divisions as DoEvalWithDivisions
            double start {fData->GetX(i) - 0.5 * width};
            double sum {};
            for(int d = 0; d < fNdiv; d++)
            {
                double x {start + (d + 0.5) * step};
                if(c.type == 'g')
                    sum += fModel->EvalGaussShape(c.idx, x, p);
                else if(c.type == 'v')
                    sum += fModel->EvalVoigtShape(c.idx, x, p);
                else
                    sum += fModel->EvalPS(c.idx, x);
            }
            c.shape[i] = sum / fNdiv;
        }
        for(int k = 0; k < c.nShape; k++)
            c.last[k] = p[c.shapeIdx + k];
        c.valid = true;
    }
    // 2-> Linear combination with amplitudes
    double cte {fModel->GetCte() ? p[fModel->NPar() - 1] : 0.};
    for(int i = 0; i < nbins; i++)
    {
        double y {cte};
        for(const auto& c : fComps)
            y += p[c.ampIdx] * c.shape[i];
        fYFit[i] = y;
    }
}

void Fitters::Objective::Print() const
{
    std::cout << BOLDGREEN << "---- Objective func settings ----" << '\n';
    std::cout << "-> Method       : " << (fUseLogLikelihood ? "LogLikelihood (Poisson)" : "Chi2") << '\n';
    std::cout << "-> UseDivisions ? " << std::boolalpha << fUseDivisions << '\n';
    std::cout << "-> Ndiv         : " << fNdiv << '\n';
    std::cout << "-> UseIntegral ? " << std::boolalpha << fUseIntegral << '\n';
    std::cout << "-> UseCache    ? " << std::boolalpha << (fUseCache && fUseDivisions && !fUseIntegral) << '\n';
    std::cout << "------------------------------" << RESET << '\n';
}
