#include "FitModel.h"

#include "TF1.h"
#include "TF1Convolution.h"
#include "TMath.h"
#include "TRegexp.h"
#include "TSpline.h"

#include "PhysColors.h"

#include <algorithm>
#include <cmath>
#include <functional>
#include <ios>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

Fitters::Model::Model(int ngaus, int nvoigt, const std::vector<TH1D>& ps, bool withCte)
    : fNGauss(ngaus),
      fNVoigt(nvoigt),
      fNPS(ps.size()),
      fPS(ps),
      fCte(withCte)
{
    fPars = std::vector<double>(NPar());
    fParNames = std::vector<std::string>(NPar());
    fChart = std::vector<std::pair<std::string, unsigned int>>(NPar());
    InitFuncParNames();
    InitParNames();
    InitSplines();
}

void Fitters::Model::InitSplines()
{
    for(const auto& h : fPS)
        fSpePS.push_back(std::make_shared<TSpline3>(&h, "b2,e2", 0, 0));
}

double Fitters::Model::EvalPS(unsigned int i, double x) const
{
    if(fUseSpline)
        return fSpePS[i]->Eval(x);
    else
    {
        auto bin {fPS[i].GetXaxis()->FindBin(x)};
        return fPS[i].GetBinContent(bin);
    }
}

void Fitters::Model::InitFuncParNames()
{
    fFuncParNames = {
        {"g", {"_Amp", "_Mean", "_Sigma"}},
        {"v", {"_Amp", "_Mean", "_Sigma", "_Lg"}},
        {"ps", {"_Amp"}},
        {"cte", {"_Amp"}},
    };
}

void Fitters::Model::InitParNames()
{
    // Gaus
    for(unsigned int i = 0; i < fNGauss; i++)
    {
        for(unsigned int p = 0; p < fNParGauss; p++)
        {
            unsigned int idx {i * fNParGauss + p};
            // Set parameter name
            fParNames[idx] = "g" + std::to_string(i) + fFuncParNames["g"][p];
            // Push to chart
            fChart[idx] = {"g", i};
        }
    }
    unsigned int offset {static_cast<unsigned int>(fNGauss * fNParGauss)};
    // Voigt
    for(unsigned int i = 0; i < fNVoigt; i++)
    {
        for(unsigned int p = 0; p < fNParVoigt; p++)
        {
            unsigned int idx {i * fNParVoigt + p + offset};
            // Set name
            fParNames[idx] = "v" + std::to_string(i) + fFuncParNames["v"][p];
            // Push to chart
            fChart[idx] = {"v", i};
        }
    }
    offset += fNVoigt * fNParVoigt;
    // Phase spaces
    for(unsigned int i = 0; i < fNPS; i++)
    {
        for(unsigned int p = 0; p < fNParPS; p++)
        {
            unsigned int idx {i * fNParPS + p + offset};
            // Set name
            fParNames[idx] = "ps" + std::to_string(i) + fFuncParNames["ps"][p];
            // Chart
            fChart[idx] = {"ps", i};
        }
    }
    offset += fNPS * fNParPS;
    // Constant
    if(fCte)
    {
        // Set name
        fParNames[offset] = "cte0_Amp";
        // Push to chart
        fChart[offset] = {"cte", 0};
    }
}

std::pair<std::string, int> Fitters::Model::GetTypeIdx(const std::string& name) const
{

    std::string func {TString(name)(TRegexp("[a-z]+"))};
    int idx {std::stoi(TString(name)(TRegexp("[0-9]+")))};
    return {func, idx};
}

unsigned int Fitters::Model::GetIdxFromLabel(const std::string& typeIdx, unsigned int par) const
{
    // Attach label of parameter
    auto [name, idx] {GetTypeIdx(typeIdx)};
    auto label {typeIdx + fFuncParNames.at(name).at(par)};
    // And find index in vector
    for(unsigned int i = 0, size = fParNames.size(); i < size; i++)
    {
        if(fParNames[i] == label)
            return i;
    }
    throw std::runtime_error("Model::GetIdxFromLabel(): could not locate idx of label");
}

Fitters::Model::ParVec Fitters::Model::UnpackParameters(const double* pars) const
{
    ParPack gaus(fNGauss);
    ParPack voigt(fNVoigt);
    ParPack ps(fNPS);
    ParPack cte(fCte);
    for(int p = 0; p < NPar(); p++)
    {
        auto [type, idx] {fChart[p]};
        if(type == "g")
            gaus[idx].push_back(pars[p]);
        else if(type == "v")
            voigt[idx].push_back(pars[p]);
        else if(type == "ps")
            ps[idx].push_back(pars[p]);
        else if(type == "cte")
            cte[idx].push_back(pars[p]);
        else
            throw std::runtime_error("Model::UnpackParameters(): received wrong type of func");
    }
    return {std::move(gaus), std::move(voigt), std::move(ps), std::move(cte)};
}

unsigned int Fitters::Model::NPar() const
{
    return fNGauss * fNParGauss + fNVoigt * fNParVoigt + fNPS * fNParPS + static_cast<int>(fCte);
}

double Fitters::Model::EvalWithPacks(double x, ParPack& gaus, ParPack& voigt, ParPack& phase, ParPack& cte) const
{
    double ret {};
    // Run for every function
    // 1-->Gaussians
    for(int g = 0; g < fNGauss; g++)
        ret += gaus[g][0] * TMath::Gaus(x, gaus[g][1], gaus[g][2]);
    // 2-->Voigts
    for(int v = 0; v < fNVoigt; v++)
    {
        if(fGammaFuncs.count(v))
        {
            if(fConvObjs.count(v))
            {
                ret += voigt[v][0] * (*fConvObjs.at(v))(&x, nullptr);
            }
            else
            {
                throw std::runtime_error( // CAMBIAR ESTO
                    "Model::EvalWithPacks(): gamma function exists for this Voigt but no convolution spline found. "
                    "Please compute convolution splines before calling EvalWithPacks.");
            }
        }
        else
        {
            // Without penetrability, use standard Voigt from ROOT
            ret += voigt[v][0] * TMath::Voigt(x - voigt[v][1], voigt[v][2], voigt[v][3]);
        }
    }
    // 3-->Phase spaces
    for(int ps = 0; ps < fNPS; ps++)
    {
        auto val {EvalPS(ps, x)};
        ret += phase[ps].front() * val;
    }
    // Sum cte contribution
    if(fCte)
        ret += cte[0].front();
    return ret;
}

double Fitters::Model::EvalGaussShape(int g, double x, const double* p) const
{
    int off {g * fNParGauss};
    return TMath::Gaus(x, p[off + 1], p[off + 2]); // model order: gaus, voigt, ps, cte
}

double Fitters::Model::EvalVoigtShape(int v, double x, const double* p) const
{
    if(fGammaFuncs.count(v))
    {
        if(!fConvObjs.count(v))
            throw std::runtime_error("Model::EvalVoigtShape(): gamma function exists for this Voigt but no "
                                     "convolution found. Call TriggerConvolution before.");
        return (*fConvObjs.at(v))(&x, nullptr); // nullptr to use same pars as before
    }
    int off {fNGauss * fNParGauss + v * fNParVoigt}; // model order: gaus, voigt, ps, cte
    return TMath::Voigt(x - p[off + 1], p[off + 2], p[off + 3]);
}

double Fitters::Model::DoEvalPar(const double* xx, const double* p) const
{
    double x {xx[0]};
    // Unpack parameters = c-like array to our data structure
    // Check of null based on ROOT's forum answer
    // https://root-forum.cern.ch/t/error-on-doevalpar-with-custom-fit-model-and-root-fitter/58158/3?u=loopset
    const double* pars {(p) ? p : fPars.data()};
    auto pack = UnpackParameters(pars);
    auto gaus = pack[0];
    auto voigt = pack[1];
    auto phase = pack[2];
    auto cte = pack[3];
    // Call the public function
    return EvalWithPacks(x, gaus, voigt, phase, cte);
}

void Fitters::Model::Print() const
{
    std::cout << BOLDYELLOW << "···· Model func settings ····" << '\n';
    std::cout << "-> NGauss : " << fNGauss << '\n';
    std::cout << "-> NVoigt : " << fNVoigt << '\n';
    std::cout << "-> NPS    : " << fNPS << '\n';
    std::cout << "-> Cte    ? " << std::boolalpha << fCte << '\n';
    std::cout << "-> UseSpline ? " << std::boolalpha << fUseSpline << '\n';
    std::cout << "-> NGammaFuncs(l) : " << fGammaFuncs.size() << '\n';
    std::cout << "······························" << RESET << '\n';
}

Fitters::Model::GammaFunc Fitters::Model::InitLambda(int l, double s, double mu, double R)
{
    // Define penetrability function based on l and parameters (expresion of Gamma in R-matrix theory without Gamma0
    // parameter)
    std::function<double(double, double)> penetrability;
    double hbar {197.3269804}; // MeV*fm
    const double k {2. * mu * R * R / (hbar * hbar)};
    // x = Ex, mean = Er, s = separation energy, mu = reduced mass, R = channel radius
    if(l == 0)
    {
        // x - s = Ed = decay energy, mean = resonance energy
        penetrability = [s](double x, double mean)
        {
            double ed {x - s}, er {mean - s};
            return (ed > 0 && er > 1e-6) ? std::sqrt(ed / er) : 0.0;
        };
    }
    else if(l == 1)
    {
        penetrability = [s, k](double x, double mean)
        {
            double ed {x - s}, er {mean - s};
            if(ed <= 0 || er <= 1e-6)
                return 0.0;
            return std::pow(ed / er, 1.5) * (2 * ed / (er + ed)) * (1. + k * er) / (1. + k * ed);
        };
    }

    else if(l == 2)
    {
        penetrability = [s, k](double x, double mean)
        {
            double ed {x - s}, er {mean - s};
            if(ed <= 0 || er <= 1e-6)
                return 0.0;
            return std::pow(ed / er, 2.5) * (2 * ed / (er + ed)) * (9. + 3. * k * er + std::pow(k * er, 2)) /
                   (9. + 3. * k * ed + std::pow(k * ed, 2));
        };
    }
    else
    {
        throw std::runtime_error("Model::InitLambda(): currently only l = 0, 1, 2 are implemented");
    }
    // Now with the Gamma defined, we return the Breit-Wirgner implementation (Lorentz formula)
    // where x = Ex, mean = Er and Gamma0 is the width at resonance energy (Gamma(Er) = Gamma0)
    auto ret {[penetrability, s](double x, double mean, double Gamma0, double h)
              {
                  if(h <= 0) // evaluation at x
                  {
                      if(x <= s)
                          return 0.0;
                      double Gamma = Gamma0 * penetrability(x, mean);
                      return Gamma * 0.159154943 / ((x - mean) * (x - mean) + Gamma * Gamma / 4);
                  }
                  // Average of the BW over the cell [x - h/2, x + h/2] of the FFT grid.
                  // Analytic integral of the Lorentzian with Gamma evaluated at the cell centre:
                  // the discrete sum of the FFT becomes an exact integral -> no ripple when Gamma ~ h
                  double a {std::max(x - 0.5 * h, s)}; // nothing below threshold
                  double b {x + 0.5 * h};
                  if(b <= s)
                      return 0.0;
                  double Gamma {Gamma0 * penetrability(std::max(x, s + 1e-9), mean)};
                  if(Gamma <= 0)
                      return 0.0;
                  return (std::atan(2 * (b - mean) / Gamma) - std::atan(2 * (a - mean) / Gamma)) / (TMath::Pi() * h);
              }};
    return ret;
}

// s -> separation energy [MeV], mu -> reduced mass [MeV/c^2], R -> channel radius [fm]
void Fitters::Model::AddBWL(int vIdx, int l, double s, double mu, double R)
{
    fGammaFuncs[vIdx] = InitLambda(l, s, mu, R);
}

// Helper method to initialize or update Breit-Wigner function
void Fitters::Model::InitOrUpdateBW(int vIdx, double mean, double Gamma0, double xMin, double xMax)
{
    if(!fBWs.count(vIdx))
    {
        // Cell width of the FFT grid used by TF1Convolution: [xMin, xMax] sampled with N points
        // (ROOT does NOT extend a finite range set with SetRange, checked numerically)
        int n {fNConvolutionPoints > 0 ? fNConvolutionPoints : 10000}; // 10000 = ROOT default
        double h {(xMax - xMin) / (n - 1)};
        // Create lambda for Breit-Wigner function compatible with TF1
        auto bwLambda {[this, vIdx, h](double* x, double* p)
                       {
                           double mean {p[0]};
                           double Gamma0 {p[1]};
                           return this->fGammaFuncs.at(vIdx)(x[0], mean, Gamma0, h);
                       }};

        // Create TF1 object (2 parameters: mean and Gamma0)
        fBWs[vIdx] = std::make_shared<TF1>(("fBW_v" + std::to_string(vIdx)).c_str(), bwLambda, xMin, xMax, 2);
    }
}

// Helper method to initialize or update Gaussian function
void Fitters::Model::InitOrUpdateGaussian(int vIdx, double sigma, double xMin, double xMax)
{
    if(!fGaussians.count(vIdx))
    {
        // Create TF1 object (1 parameter: sigma)
        fGaussians[vIdx] = std::make_shared<TF1>(("fGauss_v" + std::to_string(vIdx)).c_str(),
                                                 "TMath::Gaus(x, 0, [0], true)", xMin, xMax);
    }
}

// Helper method to initialize or update Convolution function
void Fitters::Model::InitOrUpdateConvolution(int vIdx, double mean, double sigma, double Gamma0, double xMin,
                                             double xMax)
{
    // First ensure BW and Gaussian are initialized/updated
    InitOrUpdateBW(vIdx, mean, Gamma0, xMin, xMax);
    InitOrUpdateGaussian(vIdx, sigma, xMin, xMax);

    if(!fConvObjs.count(vIdx))
    {
        // Create convolution object (only once)
        fConvObjs[vIdx] = std::make_shared<TF1Convolution>(fBWs[vIdx].get(), fGaussians[vIdx].get());
        fConvObjs[vIdx]->SetRange(xMin, xMax);
        if(fNConvolutionPoints > 0)
            fConvObjs[vIdx]->SetNofPointsFFT(fNConvolutionPoints);
        // Convolution just creared: invalidate last parameters to force SetParameters below
        fLastConvPars[vIdx] = std::make_shared<std::array<double, 3>>(std::array<double, 3> {NAN, NAN, NAN});
    }
    if(!fLastConvPars.count(vIdx)) // safeguard in case fLastConvPars was not initialized for this vIdxint n
        fLastConvPars[vIdx] = std::make_shared<std::array<double, 3>>(std::array<double, 3> {NAN, NAN, NAN});

    auto& last {*fLastConvPars.at(vIdx)};
    if(last[0] != mean || last[1] != Gamma0 || last[2] != sigma)
    {
        fConvObjs[vIdx]->SetParameters(mean, Gamma0, sigma);
        last = {mean, Gamma0, sigma};
    }
}

// Simplified ComputeConvolutionSplines - now uses cached TF1s directly
void Fitters::Model::TriggerConvolution(const double* p, double xMin, double xMax)
{
    // Check if we have any gamma function, if not, no need to compute
    if(fGammaFuncs.empty())
        return;

    // Unpack parameters (once per call)
    auto pack {UnpackParameters(p)};
    auto voigt {pack[1]};

    for(const auto& [vIdx, gammaFunc] : fGammaFuncs)
    {
        double amplitude {voigt[vIdx][0]};
        double mean {voigt[vIdx][1]};
        double sigma {voigt[vIdx][2]};
        double Gamma0 {voigt[vIdx][3]};

        // Initialize or update the convolution TF1 with current parameters
        InitOrUpdateConvolution(vIdx, mean, sigma, Gamma0, xMin, xMax);
    }
}
