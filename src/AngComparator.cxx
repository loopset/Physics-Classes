#include "AngComparator.h"

#include "Rtypes.h"

#include "TAxis.h"
#include "TCanvas.h"
#include "TEfficiency.h"
#include "TF1.h"
#include "TFile.h"
#include "TFitResult.h"
#include "TGraph.h"
#include "TGraphAsymmErrors.h"
#include "TGraphErrors.h"
#include "TH1.h"
#include "TLegend.h"
#include "TLine.h"
#include "TMath.h"
#include "TMultiGraph.h"
#include "TROOT.h"
#include "TSpline.h"
#include "TString.h"
#include "TVirtualPad.h"

#include "AngGlobals.h"
#include "PhysColors.h"
#include "PhysExperiment.h"
#include "PhysSF.h"

#include <algorithm>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

Angular::Comparator::Comparator(const std::string& name, TGraphErrors* exp) : fName(name)
{
    if(exp)
        fExp = (TGraphErrors*)exp->Clone();
}

void Angular::Comparator::Add(const std::string& name, const std::string& file, int lc, int ls, int lw)
{
    // Read any two column part of a text file
    fRawTheo[name] = new TGraphErrors {file.c_str(), "%lg %lg"};
    fRawTheo[name]->SetTitle(name.c_str());
    // Process it to have the same binning as the experimental graph
    fTheo[name] = ProcessTheo(fRawTheo[name]);
    // Set title
    fTheo[name]->SetTitle(name.c_str());
    // And add key
    fKeys.push_back(name);
    // And line style
    fStyles[name] = {lc, ls, lw};
}

void Angular::Comparator::Replace(const std::string& name, TGraphErrors* gnew)
{
    if(fTheo.count(name))
        delete fTheo[name];
    if(fRawTheo.count(name))
        delete fRawTheo[name];
    // Clone to avoid modifications of passed graph
    fRawTheo[name] = (TGraphErrors*)gnew->Clone();
    fRawTheo[name]->SetTitle(name.c_str());
    fTheo[name] = ProcessTheo(fRawTheo[name]);
    fTheo[name]->SetTitle(name.c_str());
    auto it {std::find(fKeys.begin(), fKeys.end(), name)};
    if(it == fKeys.end())
        fKeys.push_back(name);
    if(!fStyles.count(name))
        fStyles[name] = {-1, 1, 3};
}

TGraphErrors* Angular::Comparator::ReadFile(const std::string& file)
{
    TGraphErrors theo {file.c_str(), "%lg %lg"};
    return ProcessTheo(&theo);
}

TGraphErrors* Angular::Comparator::ProcessTheo(TGraphErrors* theo)
{
    if(!fExp)
        return new TGraphErrors(*theo);
    // INFO: 24/01/2025. Theoretical graph is preprocessed
    //  so as it has the same binning as the experimental
    //  and the bin content is the INTEGRAL in that bin width averaged by its width
    // INFO: 11/12/2026. Now supports different binning along the hteoretical graph,
    // getting the binWidth from the error in the X axis. Now it is weighted by the
    //  solid angle element and not the bin width (integral only in theta, in phi
    // would be canceled the numerator and denominator)

    // Read the content into spline to not recreate every Eval call with the "S" option
    TSpline3 spline {"spline", (TGraph*)theo};
    // Build function to integrate in bin!
    TF1 func {"func", [&](double* x, double* p) { return spline.Eval(x[0]) * TMath::Sin(x[0] * TMath::DegToRad()); }, 0,
              180, 0};
    auto* ret {new TGraphErrors};
    for(int p = 0; p < fExp->GetN(); p++)
    {
        // Get point from fExp, this avoids problems with different binning or holes in the experimental graph
        auto x {fExp->GetPointX(p)};
        // Now integration interval comes from error in X axis that refers to bin width
        auto hw {fExp->GetErrorX(p)}; // hw = bin width / 2
        if(hw <= 0)
            throw std::runtime_error("Comparator::ProcessTheo(): experimental point without bin width in EX");
        auto low {x - hw};
        auto up {x + hw};
        // Int sin(t) dt en [low, up], con t en grados en la integral de arriba
        auto norm {(TMath::Cos(low * TMath::DegToRad()) - TMath::Cos(up * TMath::DegToRad())) * TMath::RadToDeg()};
        ret->AddPoint(x, func.Integral(low, up) / norm);
        ret->SetPointError(ret->GetN() - 1, hw, 0); // misma anchura que el experimental (la usa DoIntegral)
    }
    return ret;
}

TGraphErrors* Angular::Comparator::GetFitGraph(TGraphErrors* g, TF1* f)
{
    auto* ret {new TGraphErrors};
    for(int p = 0; p < g->GetN(); p++)
    {
        auto x {g->GetPointX(p)};
        auto y {g->GetPointY(p)};
        ret->SetPoint(ret->GetN(), x, y * f->GetParameter(0));
    }
    return ret;
}

void Angular::Comparator::Fit(double xmin, double xmax)
{
    // Set auto range if not passed
    if(xmin == -1 || xmax == -1)
    {
        xmin = fExp->GetPointX(0);
        xmax = fExp->GetPointX(fExp->GetN() - 1);
    }
    // Set fit range for later
    fFitRange = {xmin, xmax};
    // Check if exp data is empty; in that case, continue
    if(!fExp->GetN())
        return;
    if(!fTheo.size())
        return;
    // Fit is based on a TSpline
    for(const auto& name : fKeys)
    {
        auto& gt {fTheo[name]};
        auto spline {std::make_unique<TSpline3>("spline", (TGraph*)gt, "b2,e2", 0, 0)};
        auto func {
            std::make_unique<TF1>("func", [&](double* x, double* p) { return p[0] * spline->Eval(x[0]); }, 0, 180, 1)};
        // Set parameters
        func->SetParameters(1);
        func->SetParName(0, "SF");
        // And fit exp to theo!
        auto res {fExp->Fit(func.get(), "RSQN EX0", "", xmin, xmax)};
        // Add fit graph
        fFit[name] = GetFitGraph(fRawTheo[name], func.get());
        fFit[name]->SetTitle(gt->GetTitle());
        // And store results in map
        fRes[name] = TFitResult(*res.Get());
    }
    Print();
    // Compute also SF from integral
    DoSFfromIntegral();
}

void Angular::Comparator::Print() const
{
    if(!fExp->GetN())
        return;
    std::cout << BOLDYELLOW << "···· Comparator for " << fName << " ····" << '\n';
    std::cout << "·· Fitted in range [" << fFitRange.first << ", " << fFitRange.second << "] deg" << '\n';
    for(const auto& name : fKeys)
    {
        auto& res {fRes.at(name)};
        std::cout << "-> Model : " << name << '\n';
        std::cout << "   SF    : " << res.Value(0) << " +/- " << res.Error(0) << '\n';
        auto chi2 {res.Chi2()};
        auto ndf {res.Ndf()};
        std::cout << "   chi2  : " << chi2 << '\n';
        std::cout << "   ndf   : " << ndf << '\n';
        std::cout << "   chi2 / ndf : " << chi2 / ndf << '\n';
    }
    std::cout << "······························" << RESET << '\n';
}

TLegend* Angular::Comparator::BuildLegend(double width, double height)
{
    auto* l {new TLegend {width, height}};
    l->SetFillStyle(0);
    l->SetBorderSize(0);
    return l;
}

TVirtualPad*
Angular::Comparator::Draw(const TString& title, bool logy, bool withSF, double offset, TVirtualPad* pad, bool withChi)
{
    // Draw all using a TMultiGraph
    fMulti = new TMultiGraph;
    fMulti->SetTitle((fName + ";#theta_{" + (gIsLab ? "Lab" : "CM") + "} [#circ];d#sigma / d#Omega [mb / sr]").c_str());
    // Create a legend
    auto* leg {BuildLegend()};
    // 1-> Add experimental
    if(fExp->GetN())
    {
        auto* gdraw {(TGraphErrors*)fExp->Clone()};
        // Set the error on the x-axis to 0 to plot it
        for(int p = 0; p < gdraw->GetN(); p++)
            gdraw->SetPointError(p, 0, gdraw->GetErrorY(p));
        gdraw->SetMarkerStyle(25);
        gdraw->SetLineWidth(2);
        leg->AddEntry(gdraw, "Exp", "pe");
        fMulti->Add(gdraw, "p");
    }
    // 2-> Add all fitted
    // In case nothing was fitted, add theoretical lines
    bool isTheo {fFit.size() == 0 || fExp->GetN() == 0};
    bool haveCustomColor {};
    for(const auto& name : fKeys)
    {
        TGraphErrors* g {};
        if(isTheo)
        {
            g = fRawTheo[name];
            withSF = false;
        }
        else
            g = fFit[name];

        // Set styles!
        auto [lc, ls, lw] {fStyles[name]};
        if(lc != -1)
        {
            g->SetLineColor(lc);
            haveCustomColor = true;
        }
        g->SetLineStyle(ls);
        g->SetLineWidth(lw);
        TString desc {name};
        if(fRes.count(name))
        {
            if(withSF)
                desc += TString::Format(" #Rightarrow SF = %.2f", fRes[name].Value(0));
            if(withChi)
                desc += TString::Format(" #cbar #chi^{2}_{#nu} = %.2f", fRes[name].Chi2() / fRes[name].Ndf());
        }
        leg->AddEntry(g, desc, "l");
        fMulti->Add(g, "c");
    }
    // Plot
    if(!pad)
    {
        // Canvas counter
        static int cCompIdx {};
        pad = new TCanvas {TString::Format("cComp%d", cCompIdx), (title.Length()) ? title : "Angular::Comparator"};
        cCompIdx++;
    }
    if(logy)
        pad->SetLogy();
    fMulti->Draw((haveCustomColor) ? "a" : "a plc pmc");
    // Set ranges
    if(fFitRange.first > 0 && fFitRange.second > 0)
    {
        auto xmin {fFitRange.first - offset};
        fMulti->GetXaxis()->SetLimits((xmin < 0) ? 0 : xmin, fFitRange.second + offset);
    }
    if((isTheo || logy) && fExp->GetN())
    {
        if(isTheo)
        {
            // Range in X
            auto xmin {TMath::MinElement(fExp->GetN(), fExp->GetX())};
            auto xmax {TMath::MaxElement(fExp->GetN(), fExp->GetX())};
            xmin -= offset;
            xmax += offset;
            fMulti->GetXaxis()->SetLimits((xmin < 0) ? 0 : xmin, xmax);
        }
        // Range in Y
        auto ymin {TMath::MinElement(fExp->GetN(), fExp->GetY())};
        auto ymax {TMath::MaxElement(fExp->GetN(), fExp->GetY())};
        double scaleMin {(logy) ? 0.1 : 0.6};
        double scaleMax {(logy) ? 10. : 1.3};
        fMulti->SetMinimum(ymin * scaleMin);
        fMulti->SetMaximum(ymax * scaleMax);
    }
    pad->Update();
    leg->Draw();
    // Somehow GetXaxis sets the selected pad and this causes
    // all posterior DrawClones to be drawn on this canvas
    // reset it!
    gROOT->SetSelectedPad(nullptr);
    return pad;
}

TCanvas* Angular::Comparator::DrawTheo()
{
    // Create multigraph
    auto* mg {new TMultiGraph};
    mg->SetTitle(
        (fName + " models;#theta_{" + (gIsLab ? "Lab" : "CM") + "} [#circ];d#sigma / d#Omega [mb / sr]").c_str());
    // Legend
    auto* leg {BuildLegend()};
    // Custom color?
    bool haveCustomColor {false};
    // Add graphs
    for(const auto& name : fKeys)
    {
        auto& g {fRawTheo[name]};
        // Set styles!
        auto [lc, ls, lw] {fStyles[name]};
        if(lc != -1)
        {
            g->SetLineColor(lc);
            haveCustomColor = true;
        }
        g->SetLineStyle(ls);
        g->SetLineWidth(lw);
        leg->AddEntry(g, name.c_str(), "l");
        mg->Add(g, "c");
    }
    // Plot
    // Canvas counter
    static int cTheoIdx {};
    auto* c {new TCanvas {TString::Format("cTheo%d", cTheoIdx), "Theo models"}};
    cTheoIdx++;
    mg->SetMinimum(1.e-3);
    mg->Draw((haveCustomColor) ? "a" : "a plc pmc");
    leg->Draw();
    return c;
}

// Compute efficiency from quotient of experimental and theoretical cross-sections.
TCanvas* Angular::Comparator::ScaleToExp(const std::string& model, PhysUtils::Experiment* exp, TGraphErrors* gcounts,
                                         TEfficiency* teff, double SF)
{
    if(!fTheo.count(model))
        throw std::runtime_error("Comparator::ScaleToExp(): could not locate model " + model);
    // Get SF
    double theoSF {1};
    double uTheoSF {0};
    if(SF != -1)
        theoSF = SF;
    else
    {
        auto fitSF {GetSF(model)};
        if(fitSF != -1)
        {
            theoSF = fitSF;
            uTheoSF = GetuSF(model);
        }
    }
    auto* gEff {new TGraphErrors};
    gEff->SetTitle("Computed");
    // fTheo[model] has a point per each experimental point: Y = theoretical value averaged in the bin, EX = half-width
    auto* gt {fTheo[model]};

    // And manually set contents
    for(int p = 0; p < gcounts->GetN(); p++)
    {
        auto theta {gcounts->GetPointX(p)};
        // Search for the corresponding point in fTheo (in case of missing point in experimental graph)
        int ip {-1};
        for(int q = 0; q < gt->GetN(); q++)
        {
            if(std::abs(gt->GetPointX(q) - theta) < 1e-6)
            {
                ip = q;
                break;
            }
        }
        if(ip == -1)
        {
            std::cout << "Comparator::ScaleToExp(): no theory for theta = " << theta << ", skipping point" << '\n';
            continue;
        }
        auto hw {gt->GetErrorX(ip)};
        auto xstheo {gt->GetPointY(ip)};
        auto thetaMin {theta - hw};
        auto thetaMax {theta + hw};
        auto Omega {TMath::TwoPi() *
                    (TMath::Cos(thetaMin * TMath::DegToRad()) - TMath::Cos(thetaMax * TMath::DegToRad()))};
        auto N {gcounts->GetPointY(p)};
        auto denom {exp->GetNb() * exp->GetNt() * theoSF * xstheo * Omega};
        auto eff {N / denom};
        eff *= 1e27; // properly convert mb units to cm2 in xs * Nt
        // Compute uncertainty
        auto coeffN {1. / (exp->GetNb() * exp->GetNt() * theoSF * xstheo * Omega)};
        auto uN {TMath::Sqrt(N)};
        auto coeffNb {-N / (exp->GetNt() * Omega * theoSF * xstheo) / TMath::Power(exp->GetNb(), 2)};
        auto uNb {exp->GetUNb()};
        auto coeffSF {-N / (exp->GetNt() * exp->GetNb() * xstheo * Omega) / TMath::Power(theoSF, 2)};
        auto ueff {TMath::Sqrt(coeffN * coeffN * uN * uN + coeffNb * coeffNb * uNb * uNb +
                               coeffSF * coeffSF * uTheoSF * uTheoSF)};
        ueff *= 1e27;
        // Fill (with skipped points: index not necessarily equal to p)
        auto idx {gEff->GetN()};
        gEff->SetPoint(idx, theta, eff);
        gEff->SetPointError(idx, 0, ueff);
    }

    // Draw
    // Counter
    static int cScaleIdx {};
    auto* c {new TCanvas {TString::Format("cScale%d", cScaleIdx), "Scaling to exp"}};
    // Increase counter
    cScaleIdx++;
    // Create multigraph to draw all together
    TGraphAsymmErrors* gteff {};
    if(teff)
    {
        gteff = teff->CreateGraph();
        gteff->SetTitle("Simulated");
    }

    auto* mg {new TMultiGraph};
    mg->SetTitle(TString::Format("Eff. for %s;#theta_{%s} [#circ];#epsilon", model.c_str(), gIsLab ? "Lab" : "CM"));
    gEff->SetMarkerStyle(24);
    gEff->SetLineWidth(2);
    gEff->SetLineColor(kMagenta);
    mg->Add(gEff);
    if(gteff)
    {
        gteff->SetLineWidth(2);
        gteff->SetLineColor(8);
        gteff->SetFillStyle(0);
        mg->Add(gteff);
    }
    mg->Draw("apl");
    c->BuildLegend();

    return c;
}

TCanvas* Angular::Comparator::QuotientPerPoint()
{
    // Create quotients
    auto* mg {new TMultiGraph};
    mg->SetTitle(TString::Format("%s;#theta_{%s} [#circ];Quotient exp / theo", fName.c_str(), gIsLab ? "Lab" : "CM"));
    for(const auto& key : fKeys)
    {
        auto& gtheo {fTheo[key]};
        auto* gq {new TGraphErrors};
        for(int p = 0; p < fExp->GetN(); p++)
        {
            auto xexp {fExp->GetPointX(p)};
            auto yexp {fExp->GetPointY(p)};
            // Eval theoretical
            auto ytheo {gtheo->Eval(xexp, nullptr, "S")};
            auto uq {1. / ytheo * fExp->GetErrorY(p)};
            // Fill with quotient
            gq->SetPoint(p, xexp, yexp / ytheo);
            gq->SetPointError(p, 0, uq);
        }
        gq->SetTitle(key.c_str());
        gq->SetMarkerStyle(24);
        gq->SetLineWidth(2);
        mg->Add(gq);
    }
    static int cQIdx {};
    auto* c {new TCanvas {TString::Format("cQuot%d", cQIdx), "Quotient theo to exp"}};
    cQIdx++;
    mg->Draw("apl plc pmc");
    c->BuildLegend();
    return c;
}

double Angular::Comparator::GetSF(const std::string& model)
{
    if(fRes.count(model))
        return fRes[model].Parameter(0);
    else
    {
        std::cout << BOLDRED << "Angular::Comparator::GetSF(): cannot get SF because model " << model
                  << " hasn't been fitted yet" << RESET << '\n';
        return -1;
    }
}

double Angular::Comparator::GetuSF(const std::string& model)
{
    if(fRes.count(model))
        return fRes[model].Error(0);
    else
    {
        std::cout << BOLDRED << "Angular::Comparator::GetuSF(): cannot get u(SF) because model " << model
                  << " hasn't been fitted yet" << RESET << '\n';
        return -1;
    }
}

void Angular::Comparator::Write(const std::string& file)
{
    auto f {std::make_unique<TFile>(file.c_str(), "recreate")};
    // Save in two vectors (std::map not supported wo dict in root file)
    std::vector<std::string> names;
    std::vector<PhysUtils::SpectroscopicFactor> sfs, intsfs;
    for(const auto& [model, res] : fRes)
    {
        names.push_back(model);
        sfs.emplace_back(res.Parameter(0), res.ParError(0), res.Chi2() / res.Ndf(), res.Ndf());
    }
    // If integrated SFs
    if(fIntSFs.size())
    {
        for(const auto& [model, pair] : fIntSFs)
            intsfs.emplace_back(pair.first, pair.second, -1, -1);
        f->WriteObject(&intsfs, "IntSFs");
    }
    f->WriteObject(&names, "Models");
    f->WriteObject(&sfs, "SFs");
    f->WriteObject(fMulti, "MultiGraph");
}

void Angular::Comparator::Write(const std::string& key, const std::string& file)
{
    bool weOwnFile {};
    TFile* f {};
    if(file.length())
    {
        f = new TFile {file.c_str(), "recreate"};
        weOwnFile = true;
    }
    else
        f = gFile;
    // Create collection
    PhysUtils::SFCollection sfcol;
    for(const auto& [model, res] : fRes)
        sfcol.Add(model, {res.Parameter(0), res.ParError(0), res.Chi2() / res.Ndf(), (int)res.Ndf()});
    // Integrated SFs
    PhysUtils::SFCollection intcol;
    for(const auto& [model, pair] : fIntSFs)
        intcol.Add(model, {pair.first, pair.second, -1, -1});
    // Write!
    f->cd();
    f->WriteObject(&sfcol, (key + "_sfs").c_str());
    if(fIntSFs.size())
        f->WriteObject(&intcol, (key + "_intsfs").c_str());
    if(fMulti)
        f->WriteObject(fMulti, (key + "_mg").c_str());
    if(weOwnFile)
    {
        f->Close();
        delete f;
    }
}

std::pair<double, double> Angular::Comparator::IntegralExp()
{
    // MC model just in case... but not needed
    // Sum of i.i.d gaussian variables is gaussian
    // and so are our uncertainties
    // std::vector<double> ints;
    // for(int i = 0; i < 10000; i++)
    // {
    //     TGraphErrors git {};
    //     for(int p = 0; p < fExp->GetN(); p++)
    //     {
    //         auto x {fExp->GetPointX(p)};
    //         auto y {fExp->GetPointY(p)};
    //         auto uy {fExp->GetErrorY(p)};
    //         git.AddPoint(x, gRandom->Gaus(y, uy));
    //     }
    //     ints.push_back(DoIntegral(&git));
    // }
    // auto mean {TMath::Mean(ints.begin(), ints.end())};
    // auto stddev {TMath::StdDev(ints.begin(), ints.end())};
    // std::cout << "MC mean : " << mean << '\n';
    // std::cout << "MC std : " << stddev << '\n';
    return DoIntegral(fExp);
}

double Angular::Comparator::IntegralModel(const std::string& model)
{
    if(fTheo.count(model))
        return DoIntegral(fTheo[model]).first;
    else
        return -11.;
}

std::pair<double, double> Angular::Comparator::DoIntegral(TGraphErrors* g, double xmin, double xmax)
{
    // Integrate by sum of points, including the element of solid angle dOmega = sinTheta dTheta dPhi
    // But since we have discrete points with constant binning, = 2Pi * BinWidth * Sum(y_i sinTheta_i)
    // We assume that X points are BIN CENTRES
    double integral {};
    double uncertainty {};
    for(int p = 0; p < g->GetN(); p++)
    {
        auto theta {g->GetPointX(p)};
        auto hw {g->GetErrorX(p)};
        if(xmin != -11 && theta < xmin)
            continue;
        if(xmax != -11 && theta > xmax)
            continue;
        // Common factor to both nominal value and uncertainty
        auto dOmega {TMath::TwoPi() *
                     (TMath::Cos((theta - hw) * TMath::DegToRad()) - TMath::Cos((theta + hw) * TMath::DegToRad()))};
        integral += dOmega * g->GetPointY(p);
        uncertainty += TMath::Power(dOmega * g->GetErrorY(p), 2);
    }
    return {integral, TMath::Sqrt(uncertainty)};
}

void Angular::Comparator::DoSFfromIntegral()
{
    // Compute integrals!
    auto exp {IntegralExp()};
    for(const auto& [key, g] : fTheo)
    {
        auto theo {IntegralModel(key)};
        fIntSFs[key] = {exp.first / theo, exp.second / theo};
    }
}

TCanvas* Angular::Comparator::DrawSFfromIntegral(bool print)
{
    // Create histograms for models
    static int counter {};
    auto* hint {new TH1D {TString::Format("hInt%d", counter), "Integrated xs;Model;#sigma [mb]",
                          static_cast<int>(fTheo.size()), 0, static_cast<double>(fTheo.size() + 1)}};
    hint->SetFillColor(38);
    hint->SetBarWidth(0.4);
    hint->SetBarOffset(0.5 - 0.4 / 2);
    auto* hsf {new TH1D {TString::Format("hSFInt%d", counter), "SF from integrated xs;Model;SF",
                         static_cast<int>(fTheo.size()), 0, static_cast<double>(fTheo.size() + 1)}};
    hsf->SetFillColor(8);
    hsf->SetBarWidth(0.4);
    hsf->SetBarOffset(0.5 - 0.4 / 2);
    int bin {1};
    for(const auto& [key, _] : fTheo)
    {
        hint->GetXaxis()->SetBinLabel(bin, key.c_str());
        hsf->GetXaxis()->SetBinLabel(bin, key.c_str());
        bin++;
    }
    // Compute integrals again to plot histograms
    auto exp {IntegralExp()};
    std::vector<double> theos, sfs;
    if(print)
    {
        std::cout << BOLDGREEN << "·· Integrated cross-sections" << '\n';
        std::cout << "-> Experimental : " << '\n';
        std::cout << "   Integral     : " << exp.first << " +/- " << exp.second << " mb" << '\n';
    }
    for(const auto& [key, g] : fTheo)
    {
        theos.push_back(IntegralModel(key));
        sfs.push_back(fIntSFs[key].first);
        if(print)
        {
            std::cout << "-> Model    : " << key << '\n';
            std::cout << "   Integral : " << theos.back() << " mb" << '\n';
            std::cout << "   SF       : " << fIntSFs[key].first << " +/- " << fIntSFs[key].second << " mb" << '\n';
        }
    }
    if(print)
        std::cout << "····················" << '\n' << RESET;
    // Fill histos
    bin = 1;
    for(int i = 0; i < theos.size(); i++)
    {
        hint->SetBinContent(bin, theos[i]);
        hsf->SetBinContent(bin, sfs[i]);
        bin++;
    }
    // Plot!
    auto* c {new TCanvas {TString::Format("cCompInt%d", counter), "Integrated xs canvas"}};
    counter++;
    c->DivideSquare(2);
    c->cd(1);
    hint->Draw("b");
    // Draw also line for experimental value
    gPad->Update();
    auto* line {new TLine {gPad->GetUxmin(), exp.first, gPad->GetUxmax(), exp.first}};
    line->SetLineColor(8);
    line->SetLineWidth(2);
    line->SetLineStyle(2);
    line->Draw();
    if(exp.first < gPad->GetUymin())
        hint->GetYaxis()->SetRangeUser(0.75 * exp.first, gPad->GetUymax());
    c->cd(2);
    hsf->Draw("b");
    // WOrkaround to avoid errors with DrawClones outside class
    gROOT->SetSelectedPad(nullptr);
    return c;
}
