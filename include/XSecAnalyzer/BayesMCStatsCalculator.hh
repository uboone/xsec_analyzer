#pragma once

// Standard library includes
#include <cmath>
#include <utility>
#include <vector>

// ROOT includes
#include "TF1.h"
#include "TF1Convolution.h"
#include "TGraph.h"
#include "TMath.h"

// Free function used as the PDF for TF1 objects. Implements a scaled
// Poisson likelihood treated as a posterior (flat prior) over the true
// expectation mu.
// Parameters: [0]=meas, [1]=sigma2, [2]=weight, [3]=llimit, [4]=hlimit
double Prop_Poisson_Pdf( double* x, double* par );

// Computes the Bayesian posterior variance for a sum of independent
// Poisson-like contributions, each characterized by an observed count,
// its variance (sum of squared weights), and a POT/efficiency weight.
// Adapted from the Wire-Cell LEEana Bayes class:
// https://github.com/BNLIF/wcp-uboone-bdt/blob/main/inc/WCPLEEANA/bayes.h
class BayesMCStatsCalculator {

  public:

    BayesMCStatsCalculator();
    ~BayesMCStatsCalculator();

    // Register one measurement component. For nonzero meas the weight
    // is forced to 1; for zero meas it encodes the POT scaling.
    void add_meas_component( double meas, double sigma2, double weight,
      int flag = 1 );

    // Convolve all registered components to get the total posterior
    void do_convolution();

    // Variance of the posterior via numerical integration
    double get_covariance();

    // MC sampling fallback (100k throws)
    double get_covariance_mc();

    // Bayesian credible interval
    std::pair<double, double> calculate_lower_upper( double nsigma );

    inline TF1* get_f_conv() { return f_conv_; }
    inline TF1* get_f_conv_num() { return f_conv_num_; }
    inline TF1* get_f( int i ) { return meas_pdf_vec_.at(i); }
    inline TF1* get_f_num( int i ) { return f1_num_vec_.at(i); }
    inline double get_mean() { return mean_; }

  private:

    int num_component_;

    std::vector<double> meas_vec_;
    std::vector<double> sig2_vec_;
    std::vector<double> weight_vec_;

    std::vector<TF1*> meas_pdf_vec_;
    std::vector<TF1*> f1_num_vec_;
    std::vector<TF1*> f_conv_vec_;
    std::vector<TF1*> f_test_vec_;

    std::vector<TF1Convolution*> conv_vec_;

    TF1* f_conv_;
    TF1* f_conv_num_;
    TGraph* g1_;

    double llimit_;
    double hlimit_;

    double mean_;
    double acc_sigma2_;
    double sigma_;

};
