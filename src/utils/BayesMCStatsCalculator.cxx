// XSecAnalyzer includes
#include "XSecAnalyzer/BayesMCStatsCalculator.hh"

BayesMCStatsCalculator::BayesMCStatsCalculator()
  : num_component_( 0 )
  , mean_( 0 )
  , acc_sigma2_( 0 )
  , sigma_( 1 )
  , f_conv_( 0 )
  , f_conv_num_( 0 )
  , g1_( 0 )
{
}

BayesMCStatsCalculator::~BayesMCStatsCalculator() {
  for ( auto it = meas_pdf_vec_.begin(); it != meas_pdf_vec_.end(); it++ ) {
    delete (*it);
  }
  for ( auto it = f1_num_vec_.begin(); it != f1_num_vec_.end(); it++ ) {
    delete (*it);
  }
  for ( auto it = conv_vec_.begin(); it != conv_vec_.end(); it++ ) {
    delete (*it);
  }
  // Note: f_conv_vec_ elements are aliased pointers. The first element
  // is the same as f_conv_ (deleted below), and subsequent elements are
  // TF1 objects constructed from TF1Convolution (also deleted below via
  // f_conv_). The original Wire-Cell code intentionally comments out
  // deletion of f_conv_vec_ to avoid double-free.
  for ( auto it = f_test_vec_.begin(); it != f_test_vec_.end(); it++ ) {
    delete (*it);
  }

  if ( f_conv_num_ != (TF1*)0 ) delete f_conv_num_;
  if ( f_conv_ != (TF1*)0 ) delete f_conv_;
  if ( g1_ != (TGraph*)0 ) delete g1_;
}

void BayesMCStatsCalculator::add_meas_component( double meas, double sigma2, double weight,
  int flag )
{
  meas_vec_.push_back( meas );
  sig2_vec_.push_back( sigma2 );

  if ( meas == 0 )
    weight_vec_.push_back( weight );
  else
    weight_vec_.push_back( 1 );

  mean_ += meas;
  acc_sigma2_ += sigma2;

  double tmp_llimit = 0;
  double tmp_hlimit = 0;

  if ( meas != 0 ) {
    tmp_llimit = meas - 12 * sqrt( sigma2 ) - 1;
    tmp_hlimit = meas + 12 * sqrt( sigma2 ) + 1;
  }
  else {
    tmp_llimit = meas - 10;
    tmp_hlimit = meas + 10;
  }
  if ( tmp_llimit < 0 ) tmp_llimit = 0;

  TF1* f1 = new TF1( Form("f_test_%d", num_component_),
    Prop_Poisson_Pdf, tmp_llimit, tmp_hlimit, 5 );
  f1->SetParameters( meas_vec_.back(), sig2_vec_.back(),
    weight_vec_.back(), tmp_llimit, tmp_hlimit );
  f1->SetNpx( 60000 );
  f_test_vec_.push_back( f1 );
}

void BayesMCStatsCalculator::do_convolution() {
  llimit_ = 0;
  if ( mean_ != 0 ) {
    hlimit_ = mean_ + 12 * sqrt( acc_sigma2_ ) + 1;
  }
  else {
    hlimit_ = mean_ + 10;
  }
  hlimit_ = std::max( hlimit_, mean_ * 5 + 20 );

  for ( size_t i = 0; i != meas_vec_.size(); i++ ) {
    double meas = meas_vec_.at( i );
    double sigma2 = sig2_vec_.at( i );
    double weight = weight_vec_.at( i );

    TF1* f1 = new TF1( Form("f_%d", num_component_),
      Prop_Poisson_Pdf, llimit_, hlimit_, 5 );
    f1->SetParameters( meas, sigma2, weight, llimit_, hlimit_ );
    f1->SetNpx( 60000 );
    meas_pdf_vec_.push_back( f1 );

    if ( i == 0 ) {
      f_conv_ = new TF1( Form("f_conv_%d", num_component_),
        Prop_Poisson_Pdf, llimit_, hlimit_, 5 );
      f_conv_->SetParameters( meas, sigma2, weight, llimit_, hlimit_ );
      f_conv_->SetNpx( 60000 );
      f_conv_vec_.push_back( f_conv_ );
    }
    else {
      TF1Convolution* conv = new TF1Convolution( f_conv_, f1,
        llimit_, hlimit_, true );
      conv->SetNofPointsFFT( 10000 );
      conv_vec_.push_back( conv );

      TF1* new_f_conv = new TF1( Form("f_conv_%d", num_component_),
        conv, llimit_, hlimit_, 0 );
      new_f_conv->SetNpx( 60000 );
      f_conv_vec_.push_back( new_f_conv );

      f_conv_ = new_f_conv;
    }

    num_component_++;
  }

  g1_ = new TGraph();
  g1_->SetPoint( g1_->GetN(), llimit_ - 0.2, 0 );
  g1_->SetPoint( g1_->GetN(), llimit_ - 0.1, 0 );
  for ( int idx = 0; idx <= 5000; idx++ ) {
    double xval = llimit_ + (hlimit_ - llimit_) / 5000. * (idx + 0.5);
    double yval = f_conv_->Eval( xval );
    g1_->SetPoint( g1_->GetN(), xval, yval );
  }
  g1_->SetPoint( g1_->GetN(), hlimit_ + 0.1, 0 );
  g1_->SetPoint( g1_->GetN(), hlimit_ + 0.2, 0 );

  f_conv_num_ = new TF1( Form("f_conv_num_%d", num_component_),
    [&]( double* x, double* ) {
      return g1_->Eval( x[0] );
    },
    llimit_, hlimit_, 0 );
  f_conv_num_->SetNpx( 5000 );
}

std::pair<double, double> BayesMCStatsCalculator::calculate_lower_upper( double nSigma ) {

  double value_sigma = 1 - TMath::Prob( pow(nSigma, 2), 1 );
  gErrorIgnoreLevel = 6001;

  int line = 0;

  double ratio_range_low, ratio_range_high;
  f_conv_num_->GetRange( ratio_range_low, ratio_range_high );

  double low_bound = ratio_range_low;
  double hig_bound = ratio_range_high;

  double val_typeA = 0;
  double val_typeB = 0;

  double low_integral = f_conv_num_->Integral( ratio_range_low, mean_ );
  double full_integral = f_conv_num_->Integral( ratio_range_low,
    ratio_range_high );

  double low_percentage = low_integral / full_integral;
  double analytic_result_precision = 1e-4;

  double level;

  if ( low_percentage > value_sigma / 2. ) {
    level = low_percentage - value_sigma / 2.;

    line = 0;
    val_typeA = ratio_range_low;
    val_typeB = ratio_range_high;
    while ( fabs(val_typeA - val_typeB) > analytic_result_precision ) {
      line++;
      double val_mid = (val_typeA + val_typeB) / 2;
      double y_mid = f_conv_num_->Integral( ratio_range_low, val_mid )
        / full_integral;
      if ( y_mid > level ) {
        val_typeB = val_mid;
      }
      else {
        val_typeA = val_mid;
      }

      if ( line > 30 ) {
        std::cerr << " Error: cannot find ratio_sigma_upper" << std::endl;
        break;
      }
    }
    low_bound = (val_typeA + val_typeB) / 2;

    level = 1 - level - value_sigma;

    line = 0;
    val_typeA = ratio_range_low;
    val_typeB = ratio_range_high;
    while ( fabs(val_typeA - val_typeB) > analytic_result_precision ) {
      line++;
      double val_mid = (val_typeA + val_typeB) / 2;
      double y_mid = f_conv_num_->Integral( val_mid, ratio_range_high )
        / full_integral;
      if ( y_mid > level ) {
        val_typeA = val_mid;
      }
      else {
        val_typeB = val_mid;
      }

      if ( line > 30 ) {
        std::cerr << " Error: cannot find ratio_sigma_upper" << std::endl;
        break;
      }
    }

    hig_bound = (val_typeA + val_typeB) / 2;
  }
  else {

    level = 1 - value_sigma;

    line = 0;
    val_typeA = ratio_range_low;
    val_typeB = ratio_range_high;
    while ( fabs(val_typeA - val_typeB) > analytic_result_precision ) {
      line++;
      double val_mid = (val_typeA + val_typeB) / 2;
      double y_mid = f_conv_num_->Integral( val_mid, ratio_range_high )
        / full_integral;
      if ( y_mid > level ) {
        val_typeA = val_mid;
      }
      else {
        val_typeB = val_mid;
      }

      if ( line > 30 ) {
        std::cerr << " Error: cannot find ratio_sigma_upper" << std::endl;
        break;
      }
    }

    hig_bound = (val_typeA + val_typeB) / 2;
  }

  return std::make_pair( low_bound, hig_bound );
}

double BayesMCStatsCalculator::get_covariance() {
  double sum = 0;
  double sum1 = 0;

  int npoints = f_conv_num_->GetNpx();

  double max_val = f_conv_num_->Eval( mean_ );

  for ( int i = 0; i != 10 * npoints; i++ ) {
    double x = llimit_ + (hlimit_ - llimit_) / 10. / npoints * (i + 0.5);
    double val = f_conv_num_->Eval( x );
    if ( num_component_ > 1 ) {
      if ( x < mean_ - 6 * sqrt(acc_sigma2_) || val < max_val * 1e-3 )
        continue;
    }
    double corr = 0;
    if ( mean_ != 0 )
      corr = exp( -(num_component_ - 1.) * log(x / mean_) );
    else
      corr = exp( -(num_component_ - 1.) * log(x) );

    if ( std::isinf(corr) || std::isnan(corr) ) corr = 0;

    sum  += val * pow( x - mean_, 2 ) * corr;
    sum1 += val * corr;
  }

  return sum / sum1;
}

double BayesMCStatsCalculator::get_covariance_mc() {

  double sum = 0;
  double sum1 = 0;

  for ( Int_t j = 0; j != 100000; j++ ) {
    double x = 0;
    for ( int i = 0; i != f_test_vec_.size(); i++ ) {
      x += f_test_vec_.at(i)->GetRandom();
    }
    double corr = 1;
    if ( mean_ != 0 )
      corr = exp( -(num_component_ - 1.) * log(x / mean_) );
    else
      corr = exp( -(num_component_ - 1.) * log(x) );
    if ( std::isnan(corr) || std::isinf(corr) ) corr = 0;

    sum  += pow( x - mean_, 2 ) * corr;
    sum1 += corr;
  }

  double result = sum / sum1;

  return result;
}

double Prop_Poisson_Pdf( double* x, double* par ) {
  double mu = x[0]; // expectation

  double meas   = par[0]; // actual measurement
  double sigma2 = par[1]; // sigma2 of the measurement
  double weight = par[2]; // e.g. POT scaling
  double llimit = par[3];
  double hlimit = par[4];

  double eff_weight = 1;  // effective weight
  double eff_meas = meas; // effective measurement

  if ( meas < 0 ) return 0;

  if ( meas > 0 ) {
    eff_weight = sigma2 / meas;
    eff_meas = meas / eff_weight;
  }

  double result = 0;

  if ( mu >= llimit && mu <= hlimit ) {
    if ( mu >= 0 ) {
      if ( eff_meas > 0 )
        result = std::exp( eff_meas - mu / eff_weight / weight
          + eff_meas * std::log( mu / eff_weight / eff_meas / weight ) );
      else
        result = std::exp( -mu / eff_weight / weight );
    }

    if ( std::isnan(result) || result < 0 || std::isinf(result) )
      result = 0;
  }

  return result;
}
