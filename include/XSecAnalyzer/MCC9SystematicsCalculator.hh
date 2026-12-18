#pragma once

// Standard library includes
#include <algorithm>

// STV analysis includes
#include "SystematicsCalculator.hh"
#include "BayesMCStatsCalculator.hh"

// Calculates covariance matrices describing the uncertainty on the reco-space
// event counts. Uses a default "recipe" (represented by the default enum value
// MCC9SystematicsCalculator::SystMode::ForXSec) appropriate for unfolding
// via the Wiener-SVD or D'Agostini methods (e.g., cross-section systematic
// uncertainties are evaluated fully on backgrounds but enter only via the
// response matrix for signal events).
class MCC9SystematicsCalculator : public SystematicsCalculator {

  public:

    enum SystMode { ForXSec, VaryOnlyBackground, VaryOnlySignalResponse,
      VaryOnlySignal, VaryBackgroundAndSignalDirectly };

    MCC9SystematicsCalculator( const std::string& input_respmat_file_name,
      const std::string& syst_cfg_file_name = "",
      const std::string& respmat_tdirectoryfile_name = "" );

    virtual double evaluate_observable( const Universe& univ, int reco_bin,
      int flux_universe_index = -1 ) const override;

    virtual double evaluate_observable( const Universe& univ, int reco_bin,
      std::string event_category, int flux_universe_index = -1 ) const override;

    virtual double evaluate_mc_stat_covariance( const Universe& univ,
      int reco_bin_a, int reco_bin_b ) const override;

    virtual double evaluate_data_stat_covariance( int reco_bin_a,
      int reco_bin_b, bool use_ext ) const override;

    inline void set_syst_mode( SystMode mode )
      { syst_mode_ = mode; }

    void set_use_bayesian_mc_stat( bool use )
      { use_bayesian_mc_stat_ = use; }

  protected:

    // Default to using the standard recipe of calculating covariance matrix
    // elements for a cross-section measurement
    SystMode syst_mode_ = SystMode::ForXSec;

  private:

    bool use_bayesian_mc_stat_ = false;

    mutable bool bayesian_mc_stat_ready_ = false;
    mutable std::unique_ptr< TMatrixD > bayesian_mc_stat_cov_;

    // Called lazily on first use
    void precompute_bayesian_mc_stat_covariance() const;

};

MCC9SystematicsCalculator::MCC9SystematicsCalculator(
  const std::string& input_respmat_file_name,
  const std::string& syst_cfg_file_name,
  const std::string& respmat_tdirectoryfile_name )
  : SystematicsCalculator( input_respmat_file_name,
  syst_cfg_file_name, respmat_tdirectoryfile_name )
{

}

double MCC9SystematicsCalculator::evaluate_observable( const Universe& univ,
  int reco_bin, int flux_universe_index ) const
{
  // For the MCC9SystematicsCalculator class, the observable of interest is the
  // total number of events (signal + background) in the current bin in reco
  // space
  double reco_bin_events = 0.;

  // Look up the requested reco bin so that we can determine its block index.
  // Contributions from signal true bins outside of its block will be ignored
  // to avoid double-counting.
  const auto& rbin = reco_bins_.at( reco_bin );
  int reco_block_index = rbin.block_index_;

  bool use_detVar_CV = this->is_detvar_universe( univ );

  // Get access to the CV universe. We need it regardless of the input universe
  // so that we can use it in the denominator of the smearceptance matrix
  // element. Note that we should use the detVarCV universe as the CV when the
  // input universe corresponds to a detector variation (or is the detVarCV
  // universe itself). Based on the check above, we assign a pointer to
  // either the regular or detVar CV here as appropriate.
  const Universe* cv_univ = nullptr;
  if ( use_detVar_CV ) {
    cv_univ = detvar_universes_.at( NFT::kDetVarMCCV ).get();
  }
  else {
    cv_univ = &this->cv_universe();
  }

  size_t num_true_bins = true_bins_.size();

  // We need to sum the contributions of the various true bins,
  // so loop over them while checking whether each one is associated
  // with either signal or background
  for ( size_t tb = 0u; tb < num_true_bins; ++tb ) {
    const auto& tbin = true_bins_.at( tb );

    if ( tbin.type_ == kSignalTrueBin ) {

      // Ignore contributions from signal true bins outside of the block for
      // the current reco bin. This avoids issues with double-counting.
      int true_block_index = tbin.block_index_;
      if ( reco_block_index != true_block_index ) continue;

      // Get the CV event count for the current true bin
      double denom_CV = cv_univ->hist_true_->GetBinContent( tb + 1 );

      // Get the CV expectation for the number of signal events from the
      // current true bin that fall into the current reco bin
      double numer_CV = cv_univ->hist_2d_->GetBinContent( tb + 1,
        reco_bin + 1 );

      // For the systematic variation universes, we want to assess
      // uncertainties on the signal only through the smearceptance
      // matrix. We therefore compute the smearceptance matrix element
      // here and then apply it to the CV expected event count in
      // each true bin.
      // NOTE: ROOT histogram bin numbers are one-based (bin zero is always
      // the underflow bin). Our bin indices therefore need to be offset by
      // +1 in all cases here.
      double numer = univ.hist_2d_->GetBinContent( tb + 1, reco_bin + 1 );
      double denom = univ.hist_true_->GetBinContent( tb + 1 );

      // I plan to extract the flux-averaged cross sections in terms of the
      // *nominal* flux model (as opposed to the real flux). I therefore
      // vary the numerator of the smearceptance matrix for these while
      // keeping the denominator equal to the CV expectation under the
      // nominal flux model. This is the same strategy as is used in the
      // Wire-Cell CC inclusive analysis.
      if ( flux_universe_index >= 0 ) {
        denom = denom_CV;
      }

      // If the denominator is nonzero actually calculate the fraction.
      // Otherwise, just leave it zeroed out.
      // TODO: revisit this, think about MC statistical uncertainties
      // on the empty bins
      double smearcept = 0.;
      if ( denom > 0. ) smearcept = numer / denom;

      double expected_signal = 0.;

      if ( syst_mode_ == SystMode::ForXSec
        || syst_mode_ == SystMode::VaryOnlySignalResponse )
      {
        // Compute the expected signal events in this universe
        // by multiplying the varied smearceptance matrix element
        // by the unaltered CV prediction in the current true bin.
        expected_signal = smearcept * denom_CV;
      }
      else if ( syst_mode_ == SystMode::VaryOnlySignal
             || syst_mode_ == SystMode::VaryBackgroundAndSignalDirectly )
      {
        // Use the current universe's expectation for the number of
        // reconstructed signal events from the current true bin that fall into
        // the current reco bin
        expected_signal = numer;
      }
      else if ( syst_mode_ == SystMode::VaryOnlyBackground ) {
        // Use the CV expectation for the number of reconstructed signal events
        // from the current true bin that fall into the current reco bin,
        // ignoring any systematic variation
        expected_signal = numer_CV;
      }
      else throw std::runtime_error( "Unrecognized SystMode enum value"
        " in MCC9SystematicsCalculator::evaluate_observable()" );

      // Compute the expected signal events in the current reco bin
      // with the varied smearceptance matrix (and, for flux universes,
      // the varied integrated flux)
      reco_bin_events += expected_signal;
    }
    else if ( tbin.type_ == kBackgroundTrueBin ) {

      double bkg = univ.hist_2d_->GetBinContent( tb + 1, reco_bin + 1 );
      double bkg_CV = cv_univ->hist_2d_->GetBinContent( tb + 1, reco_bin + 1 );

      if ( syst_mode_ == SystMode::ForXSec
        || syst_mode_ == SystMode::VaryOnlyBackground
        || syst_mode_ == SystMode::VaryBackgroundAndSignalDirectly )
      {
        // Use the current universe's expectation for the number of
        // background events from the current true bin that fall into
        // the current reco bin
        reco_bin_events += bkg;
      }
      else if ( syst_mode_ == SystMode::VaryOnlySignal
        || syst_mode_ == SystMode::VaryOnlySignalResponse )
      {
        // Use the CV universe's expectation for the number of
        // background events from the current true bin that fall into
        // the current reco bin, ignoring any systematic variation
        reco_bin_events += bkg_CV;
      }
      else throw std::runtime_error( "Unrecognized SystMode enum value"
        " in MCC9SystematicsCalculator::evaluate_observable()" );
    }
  } // true bins

  return reco_bin_events;
}

// overloaded version to only evaluate specific event category
double MCC9SystematicsCalculator::evaluate_observable( const Universe& univ,
  int reco_bin, std::string event_category, int flux_universe_index ) const
{
  // For the MCC9SystematicsCalculator class, the observable of interest is the
  // total number of events (signal + background) in the current bin in reco
  // space
  double reco_bin_events = 0.;

  // Look up the requested reco bin so that we can determine its block index.
  // Contributions from signal true bins outside of its block will be ignored
  // to avoid double-counting.
  const auto& rbin = reco_bins_.at( reco_bin );
  int reco_block_index = rbin.block_index_;

  bool use_detVar_CV = this->is_detvar_universe( univ );

  // Get access to the CV universe. We need it regardless of the input universe
  // so that we can use it in the denominator of the smearceptance matrix
  // element. Note that we should use the detVarCV universe as the CV when the
  // input universe corresponds to a detector variation (or is the detVarCV
  // universe itself). Based on the check above, we assign a pointer to
  // either the regular or detVar CV here as appropriate.
  const Universe* cv_univ = nullptr;
  if ( use_detVar_CV ) {
    cv_univ = detvar_universes_.at( NFT::kDetVarMCCV ).get();
  }
  else {
    cv_univ = &this->cv_universe();
  }

  size_t num_true_bins = true_bins_.size();

  // We need to sum the contributions of the various true bins,
  // so loop over them while checking whether each one is associated
  // with either signal or background

  // Select only true bin of interest based on event category
  // Construct string to check against
  std::string category_string = "category == " + event_category;

  for ( size_t tb = 0u; tb < num_true_bins; ++tb ) {
    const auto& tbin = true_bins_.at( tb );

    if (tbin.signal_cuts_ != category_string) continue;
    
    if ( tbin.type_ == kSignalTrueBin ) {

      // Ignore contributions from signal true bins outside of the block for
      // the current reco bin. This avoids issues with double-counting.
      int true_block_index = tbin.block_index_;
      if ( reco_block_index != true_block_index ) continue;

      // Get the CV event count for the current true bin
      double denom_CV = cv_univ->hist_true_->GetBinContent( tb + 1 );

      // Get the CV expectation for the number of signal events from the
      // current true bin that fall into the current reco bin
      double numer_CV = cv_univ->hist_2d_->GetBinContent( tb + 1,
        reco_bin + 1 );

      // For the systematic variation universes, we want to assess
      // uncertainties on the signal only through the smearceptance
      // matrix. We therefore compute the smearceptance matrix element
      // here and then apply it to the CV expected event count in
      // each true bin.
      // NOTE: ROOT histogram bin numbers are one-based (bin zero is always
      // the underflow bin). Our bin indices therefore need to be offset by
      // +1 in all cases here.
      double numer = univ.hist_2d_->GetBinContent( tb + 1, reco_bin + 1 );
      double denom = univ.hist_true_->GetBinContent( tb + 1 );

      // I plan to extract the flux-averaged cross sections in terms of the
      // *nominal* flux model (as opposed to the real flux). I therefore
      // vary the numerator of the smearceptance matrix for these while
      // keeping the denominator equal to the CV expectation under the
      // nominal flux model. This is the same strategy as is used in the
      // Wire-Cell CC inclusive analysis.
      if ( flux_universe_index >= 0 ) {
        denom = denom_CV;
      }

      // If the denominator is nonzero actually calculate the fraction.
      // Otherwise, just leave it zeroed out.
      // TODO: revisit this, think about MC statistical uncertainties
      // on the empty bins
      double smearcept = 0.;
      if ( denom > 0. ) smearcept = numer / denom;

      double expected_signal = 0.;

      if ( syst_mode_ == SystMode::ForXSec
        || syst_mode_ == SystMode::VaryOnlySignalResponse )
      {
        // Compute the expected signal events in this universe
        // by multiplying the varied smearceptance matrix element
        // by the unaltered CV prediction in the current true bin.
        expected_signal = smearcept * denom_CV;
      }
      else if ( syst_mode_ == SystMode::VaryOnlySignal
             || syst_mode_ == SystMode::VaryBackgroundAndSignalDirectly )
      {
        // Use the current universe's expectation for the number of
        // reconstructed signal events from the current true bin that fall into
        // the current reco bin
        expected_signal = numer;
      }
      else if ( syst_mode_ == SystMode::VaryOnlyBackground ) {
        // Use the CV expectation for the number of reconstructed signal events
        // from the current true bin that fall into the current reco bin,
        // ignoring any systematic variation
        expected_signal = numer_CV;
      }
      else throw std::runtime_error( "Unrecognized SystMode enum value"
        " in MCC9SystematicsCalculator::evaluate_observable()" );

      // Compute the expected signal events in the current reco bin
      // with the varied smearceptance matrix (and, for flux universes,
      // the varied integrated flux)
      reco_bin_events += expected_signal;
    }
    else if ( tbin.type_ == kBackgroundTrueBin ) {

      double bkg = univ.hist_2d_->GetBinContent( tb + 1, reco_bin + 1 );
      double bkg_CV = cv_univ->hist_2d_->GetBinContent( tb + 1, reco_bin + 1 );

      if ( syst_mode_ == SystMode::ForXSec
        || syst_mode_ == SystMode::VaryOnlyBackground
        || syst_mode_ == SystMode::VaryBackgroundAndSignalDirectly )
      {
        // Use the current universe's expectation for the number of
        // background events from the current true bin that fall into
        // the current reco bin
        reco_bin_events += bkg;
      }
      else if ( syst_mode_ == SystMode::VaryOnlySignal
        || syst_mode_ == SystMode::VaryOnlySignalResponse )
      {
        // Use the CV universe's expectation for the number of
        // background events from the current true bin that fall into
        // the current reco bin, ignoring any systematic variation
        reco_bin_events += bkg_CV;
      }
      else throw std::runtime_error( "Unrecognized SystMode enum value"
        " in MCC9SystematicsCalculator::evaluate_observable()" );
    }
  } // true bins

  return reco_bin_events;
}

void MCC9SystematicsCalculator::precompute_bayesian_mc_stat_covariance() const
{
  const auto& cv = this->cv_universe();
  const size_t NR = reco_bins_.size();

  std::cout << "Computing Bayesian MC stat covariance\n"
            << "  reco bins = " << NR << std::endl;

  // Step 1: Bayesian diagonal variance per reco bin
  // Each reco bin is treated as a single Bayes component. The mean is
  // the CV predicted count. The variance comes from hist_reco2d_.

  std::vector<double> bayes_diag( NR, 0. );
  std::vector<double> gauss_diag( NR, 0. );

  for ( size_t rb = 0; rb < NR; ++rb ) {

    // CV prediction in this reco bin
    double meas = this->evaluate_observable( cv, rb );

    // Gaussian variance from hist_reco2d_ Sumw2 (diagonal element).
    double err = cv.hist_reco2d_->GetBinError( rb + 1, rb + 1 );
    double sigma2 = err * err;

    // Store Gaussian diagonal for correlation rescaling later
    gauss_diag[rb] = sigma2;

    // Build Bayesian posterior
    BayesMCStatsCalculator bayes;
    bool has_component = false;

    if ( meas == 0. ) {
      // Zero observed count. If sigma2 > 0, there were events with
      // nonzero weight that could have contributed but didn't (e.g.,
      // weighted events that all ended up in other bins). Use sigma2
      // to set the scale of the exponential posterior.
      if ( sigma2 > 0. ) {
        double eff_w = std::sqrt( sigma2 );
        bayes.add_meas_component( 0., 0., eff_w );
        has_component = true;
      }
    }
    else if ( meas > 0. ) {
      bayes.add_meas_component( meas, sigma2, 1. );
      has_component = true;
    }

    if ( has_component ) {
      bayes.do_convolution();
      double var = bayes.get_covariance();
      if ( std::isnan(var) || std::isinf(var) ) {
        var = bayes.get_covariance_mc();
      }
      if ( std::isnan(var) || std::isinf(var) || var < 0. ) {
        var = sigma2; // fall back to Gaussian
      }
      bayes_diag[rb] = var;
    }
    else {
      // No valid Bayesian component — use Gaussian as-is
      bayes_diag[rb] = sigma2;
    }
  }

  // Step 2: Build full covariance matrix
  // Diagonal: Bayesian variance
  // Off-diagonal: rho_Gauss(a,b) * sqrt( Var_Bayes(a) * Var_Bayes(b) )
  // Same strategy as WC convert_wiener_sim.C, but using hist_reco2d_
  // for the exact Gaussian covariance instead of a bootstrapped estimate.

  bayesian_mc_stat_cov_ = std::make_unique< TMatrixD >( NR, NR );

  for ( size_t a = 0; a < NR; ++a ) {

    (*bayesian_mc_stat_cov_)( a, a ) = bayes_diag[a];

    for ( size_t b = a + 1; b < NR; ++b ) {

      // Gaussian off-diagonal from hist_reco2d_ Sumw2
      double gauss_err_ab = cv.hist_reco2d_->GetBinError( a+1, b+1 );
      double gauss_cov_ab = gauss_err_ab * gauss_err_ab;

      // Gaussian correlation coefficient
      double rho = 0.;
      if ( gauss_diag[a] > 0. && gauss_diag[b] > 0. ) {
        rho = gauss_cov_ab
              / std::sqrt( gauss_diag[a] * gauss_diag[b] );
        rho = std::max( -1., std::min( 1., rho ) );
      }

      // Rescale with Bayesian diagonals
      double bayes_cov_ab = rho
        * std::sqrt( bayes_diag[a] * bayes_diag[b] );

      (*bayesian_mc_stat_cov_)( a, b ) = bayes_cov_ab;
      (*bayesian_mc_stat_cov_)( b, a ) = bayes_cov_ab;
    }
  }

  bayesian_mc_stat_ready_ = true;
}

double MCC9SystematicsCalculator::evaluate_mc_stat_covariance(
  const Universe& univ, int reco_bin_a, int reco_bin_b ) const
{
  if ( use_bayesian_mc_stat_ ) {
    // Lazy precomputation: runs once, then all subsequent calls
    // just look up the cached value
    if ( !bayesian_mc_stat_ready_ ) {
      this->precompute_bayesian_mc_stat_covariance();
    }
    return (*bayesian_mc_stat_cov_)( reco_bin_a, reco_bin_b );
  }

  // Default Gaussian
  // ROOT histograms use one-based bin indices, so I correct for that here.
  // Note that using the bin error (rather than the bin contents) enables a
  // correct treatment for weighted events provided TH1::Sumw2() was called
  // before filling the histogram.
  double err = univ.hist_reco2d_->GetBinError( reco_bin_a + 1, reco_bin_b + 1 );
  double err2 = err * err;
  return err2;
}

double MCC9SystematicsCalculator::evaluate_data_stat_covariance( int reco_bin_a,
  int reco_bin_b, bool use_ext ) const
{
  const TH2D* d_hist = nullptr;
  if ( use_ext ) d_hist = data_hists2d_.at( NFT::kExtBNB ).get(); // EXT data
  else d_hist = data_hists2d_.at( NFT::kOnBNB ).get(); // BNB data
  // ROOT histograms use one-based bin indices, so I correct for that here.
  // Note that using the bin error (rather than the bin contents) enables a
  // correct treatment for weighted events provided TH1::Sumw2() was called
  // before filling the histogram.
  double err = d_hist->GetBinError( reco_bin_a + 1, reco_bin_b + 1 );
  double err2 = err * err;
  return err2;
}