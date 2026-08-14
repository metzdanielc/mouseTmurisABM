#include <RcppArmadillo.h>
#include <deque>
using namespace Rcpp;

// [[Rcpp::depends(RcppArmadillo)]]

// Helper function for bounded ratio calculation
NumericVector bounded_ratio_cpp(int n, double target_mean, double variation, double min_val = 0.0, double max_val = 10.0) {
  double scaled_mean = target_mean / max_val;
  double alpha = scaled_mean * (scaled_mean * (1 - scaled_mean) / variation - 1);
  double beta = (1 - scaled_mean) * (scaled_mean * (1 - scaled_mean) / variation - 1);
  NumericVector scaled_values = Rcpp::rbeta(n, alpha, beta);
  return scaled_values * max_val;
}

// Helper function to combine two DataFrames (rbind equivalent)
DataFrame rbind_df(DataFrame df1, DataFrame df2) {
  CharacterVector names1 = df1.names();
  int n1 = df1.nrows();
  int n2 = df2.nrows();
  int total_rows = n1 + n2;
  
  List combined(names1.size());
  combined.names() = names1;
  
  for(int i = 0; i < names1.size(); i++) {
    String colname = names1[i];
    
    if(TYPEOF(df1[colname]) == INTSXP) {
      IntegerVector col1 = df1[colname];
      IntegerVector col2 = df2[colname];
      IntegerVector combined_col(total_rows);
      std::copy(col1.begin(), col1.end(), combined_col.begin());
      std::copy(col2.begin(), col2.end(), combined_col.begin() + n1);
      combined[i] = combined_col;
    } else if(TYPEOF(df1[colname]) == REALSXP) {
      NumericVector col1 = df1[colname];
      NumericVector col2 = df2[colname];
      NumericVector combined_col(total_rows);
      std::copy(col1.begin(), col1.end(), combined_col.begin());
      std::copy(col2.begin(), col2.end(), combined_col.begin() + n1);
      combined[i] = combined_col;
    } else if(TYPEOF(df1[colname]) == LGLSXP) {
      LogicalVector col1 = df1[colname];
      LogicalVector col2 = df2[colname];
      LogicalVector combined_col(total_rows);
      std::copy(col1.begin(), col1.end(), combined_col.begin());
      std::copy(col2.begin(), col2.end(), combined_col.begin() + n1);
      combined[i] = combined_col;
    }
  }
  
  DataFrame result(combined);
  return result;
}

// Helper function to subset DataFrame by logical vector
DataFrame subset_df(DataFrame df, LogicalVector keep) {
  CharacterVector names = df.names();
  int n_keep = sum(keep);
  
  List subset_list(names.size());
  subset_list.names() = names;
  
  for(int i = 0; i < names.size(); i++) {
    String colname = names[i];
    
    if(TYPEOF(df[colname]) == INTSXP) {
      IntegerVector col = df[colname];
      IntegerVector subset_col(n_keep);
      int idx = 0;
      for(int j = 0; j < col.size(); j++) {
        if(keep[j]) {
          subset_col[idx] = col[j];
          idx++;
        }
      }
      subset_list[i] = subset_col;
    } else if(TYPEOF(df[colname]) == REALSXP) {
      NumericVector col = df[colname];
      NumericVector subset_col(n_keep);
      int idx = 0;
      for(int j = 0; j < col.size(); j++) {
        if(keep[j]) {
          subset_col[idx] = col[j];
          idx++;
        }
      }
      subset_list[i] = subset_col;
    } else if(TYPEOF(df[colname]) == LGLSXP) {
      LogicalVector col = df[colname];
      LogicalVector subset_col(n_keep);
      int idx = 0;
      for(int j = 0; j < col.size(); j++) {
        if(keep[j]) {
          subset_col[idx] = col[j];
          idx++;
        }
      }
      subset_list[i] = subset_col;
    }
  }
  
  DataFrame result(subset_list);
  return result;
}

// Helper function to calculate survival after embryonation period
double embryonation_survival(double eggs, double decay_rate, int embryonation_ticks) {
  // Each tick, eggs survive with probability (1 - decay_rate)
  // After embryonation_ticks, expected survival is eggs * (1 - decay_rate)^embryonation_ticks
  if(eggs <= 0) return 0.0;
  
  double survival_prob = pow(1.0 - decay_rate, embryonation_ticks);
  int surviving_eggs = R::rbinom(round(eggs), survival_prob);
  
  return (double)surviving_eggs;
}

// [[Rcpp::export]]
List run_worm_simulation(int ntick = 600,
                        int output_every = 10,        // save mouse data only every nth time point
                        int patch_output_every = 100,  // save patch data only every nth time point
                        bool store_patch_history = false,  // logical: save patch data y/n--set to F to improve performance
                        double eggs_per_adult = 2000.0,
                        int embryonation_ticks = 30,
                        double infectivity = 0.005,
                        double decay_rate = 0.05,
                        double virulence_halfsat = 1000.0,
                        double mass_L1 = 0.01,
                        double mass_L2 = 0.05,
                        double mass_L3 = 0.1,
                        double mass_L4 = 0.5,
                        double mass_adult = 1.0,
                        double molt_L1 = 10.0,
                        double molt_L2 = 5.0,
                        double molt_L3 = 8.0,
                        double molt_L4 = 8.0,
                        double death_adult = 40.0,
                        double death_L4 = 20.0,
                        double b1 = 0.1,
                        double c1 = 20.0,
                        double C1 = 10.0,
                        double s1 = 2.0,
                        double S1 = 100.0,
                        double I12 = 50,
                        double apop1 = 1.0/20.0,
                        double b2 = 0.1,
                        double c2 = 15.0,
                        double C2 = 10.0,
                        double s2 = 5.0,
                        double S2 = 100.0,
                        double I21 = 50,
                        double apop2 = 1.0/20.0,
                        double p = 2.0,
                        double q = 2.0,
                        double ml3 = 0.00125,
                        double ml4 = 0.00125,
                        double im_mort_adult = 300.0,
                        double im_mort_larvae = 300.0,
                        int patch_dim = 100,
                        int K = 50,
                        int Npop = 20,
                        int init_inf = 5,
                        int init_worm_burden = 3,
                        int speed = 5,
                        double mouse_lifespan = 50000.0, // Increased to remove chance of death for single-dose sims
                        double mouse_birthrate = 19.8/365.0,
                        double Th2_bias = 1,
                        double Th2_bias_variance = 0.01,
                        double max_Th2_bias = 10.0) {
  
  // Initialize patch matrix
  arma::mat patch_mat(patch_dim, patch_dim, arma::fill::zeros);
  
  // Initialize mouse matrix
  IntegerVector mouse_ids = seq(1, Npop);
  IntegerVector initial_ages(Npop);
  IntegerVector initial_x(Npop);
  IntegerVector initial_y(Npop);
  IntegerVector initial_Th1(Npop);
  
  for(int i = 0; i < Npop; i++) {
    // initial_ages[i] = (int)(R::runif(1, mouse_lifespan));
    initial_ages[i] = (int)30; // No senescence in single-dose models
    initial_x[i] = (int)(R::runif(1, patch_dim));
    initial_y[i] = (int)(R::runif(1, patch_dim));
    // initial_Th1[i] = (int)(R::runif(0, 200)); // This was the dummy value initially used for testing sims
    initial_Th1[i] = (int)(R::runif(0, 100)); // units = thousands of cells in mesenteric lymph node (MLN)
    // initial_Th1[i] = 0;
  }

  DataFrame mouse_mat = DataFrame::create(
    Named("mouseID") = mouse_ids,
    Named("tick") = IntegerVector(Npop, 0),
    Named("current_patch_x") = initial_x,
    Named("current_patch_y") = initial_y,
    Named("L1") = NumericVector(Npop, 0.0),
    Named("L2") = NumericVector(Npop, 0.0),
    Named("L3") = NumericVector(Npop, 0.0),
    Named("L4") = NumericVector(Npop, 0.0),
    Named("adult_worms") = NumericVector(Npop, 0.0),
    Named("age_ticks") = initial_ages,
    Named("speed") = IntegerVector(Npop, speed),
    Named("Th1") = initial_Th1,
    Named("Th2") = NumericVector(Npop, 0.0),
    Named("worm_mass") = NumericVector(Npop, 0.0)
);
  
// Create age-structured vectors for all mice
std::vector<std::vector<double>> L1_ages(Npop);
std::vector<std::vector<double>> L2_ages(Npop);
std::vector<std::vector<double>> L3_ages(Npop);
std::vector<std::vector<double>> L4_ages(Npop);

// Initialize all age vectors to zeros
for(int i = 0; i < Npop; i++) {
  L1_ages[i].resize(molt_L1, 0.0);
  L2_ages[i].resize(molt_L2, 0.0);
  L3_ages[i].resize(molt_L3, 0.0);
  L4_ages[i].resize(molt_L4, 0.0);
}
  
  // Set initial infections
IntegerVector mouse_indices = seq(0, Npop - 1);
mouse_indices = sample(mouse_indices, init_inf, false);
for(int i = 0; i < init_inf; i++) {
  int idx = mouse_indices[i];
  L1_ages[idx][0] = init_worm_burden;  // All start at day 0
}

// Update L1 totals in mouse_mat
NumericVector L1 = mouse_mat["L1"];
for(int i = 0; i < Npop; i++) {
  L1[i] = std::accumulate(L1_ages[i].begin(), L1_ages[i].end(), 0.0);
}

  NumericVector Th1 = as<NumericVector>(mouse_mat["Th1"]);
  NumericVector Th2 = mouse_mat["Th2"];
  
  // IntegerVector mouse_indices = seq(0, Npop - 1);
  // mouse_indices = sample(mouse_indices, init_inf, false); // without replacement

  // for(int i = 0; i < init_inf; i++) {
  //     adult_worms[mouse_indices[i]] = init_worm_burden;
  // }
  
  // Calculate Th2 from Th1 and bias
  NumericVector th2_ratios = bounded_ratio_cpp(Npop, Th2_bias, Th2_bias_variance, 0.0, max_Th2_bias);
  for(int i = 0; i < Npop; i++) {
    Th2[i] = round(Th1[i] * th2_ratios[i]);
  }
  
  // Calculate initial worm mass
  NumericVector adult_worms = mouse_mat["adult_worms"];
  NumericVector L2 = mouse_mat["L2"];
  NumericVector L3 = mouse_mat["L3"];
  NumericVector L4 = mouse_mat["L4"];
  NumericVector worm_mass = mouse_mat["worm_mass"];
  
  for(int i = 0; i < Npop; i++) {
    // worm_mass[i] = L1[i] * mass_L1 + L2[i] * mass_L2 + L3[i] * mass_L3 + 
    //                L4[i] * mass_L4 + adult_worms[i] * mass_adult;  // this is volume, not mass
    worm_mass[i] = 1.1 * (L1[i] * mass_L1 + L2[i] * mass_L2 + L3[i] * mass_L3 + L4[i] * mass_L4 + adult_worms[i] * mass_adult); // mass = 1.1 mg / mm^3
  }
  
  // Write initial values back to mouse_mat
  mouse_mat["L1"] = L1;
  mouse_mat["worm_mass"] = worm_mass;
  
  // Storage for output
  List out_mousemat;
  List out_patchmat;
  
  // Add initial state to output
  out_mousemat.push_back(clone(mouse_mat));
  
  arma::mat patchmat_temp(patch_dim, patch_dim, arma::fill::zeros);
  
  // Separate storage: one for simulation, one for output
  std::deque<arma::mat> patch_history;  // For simulation (rolling window)
  std::vector<arma::mat> patch_output;  // For output (stored at specified frequency)
  
  // Store initial patch state if storing patch history
  if(store_patch_history) {
    patch_output.push_back(patchmat_temp);
  }
  
  // Main simulation loop
  for(int t = 1; t <= ntick; t++) {
    
    // // Extract fresh worm counts at the start of each tick
    // // This ensures egg deposition uses current values, not stale ones
    // NumericVector L1 = mouse_mat["L1"];
    // NumericVector L2 = mouse_mat["L2"];
    // NumericVector L3 = mouse_mat["L3"];
    // NumericVector L4 = mouse_mat["L4"];
    // NumericVector adult_worms = mouse_mat["adult_worms"];
    // NumericVector worm_mass = mouse_mat["worm_mass"];
    
    // Handle embryonated eggs
    if(t <= embryonation_ticks) {
      patch_mat.fill(0.0);
    } else {
      // Get the patch state from embryonation_ticks ago
      // patch_history[0] is the oldest, back() is newest
      int history_index = patch_history.size() - embryonation_ticks - 1;
      if(history_index >= 0 && history_index < (int)patch_history.size()) {
        patch_mat = patch_history[history_index];
      } else {
        patch_mat.fill(0.0);
      }
    }
    
    // Get temporary patch matrix from previous time step
    if(t > 1 && patch_history.size() > 0) {
      patchmat_temp = patch_history.back();
    } else {
      patchmat_temp.fill(0.0);
    }
    
    // Movement and egg deposition loop
    for(int s = 0; s < speed; s++) {
      
      // Get current mouse positions
      IntegerVector current_patch_x = mouse_mat["current_patch_x"];
      IntegerVector current_patch_y = mouse_mat["current_patch_y"];
      int n_mice = current_patch_x.size();
      
      // Deposit eggs in current patch
      for(int i = 0; i < n_mice; i++) {
        int x = current_patch_x[i] - 1; // Convert to 0-based
        int y = current_patch_y[i] - 1; // Convert to 0-based
        if(x >= 0 && x < patch_dim && y >= 0 && y < patch_dim) {
          patchmat_temp(y, x) += eggs_per_adult / speed * round(10 * adult_worms[i]) / 10; // round adults to 1st decimal to prevent tiny fractional egg accumulations
        }
      }
      
      // Move mice (random walk)
      for(int i = 0; i < n_mice; i++) {
        current_patch_x[i] += (int)(R::runif(0, 3)) - 1; // -1, 0, 1
        current_patch_y[i] += (int)(R::runif(0, 3)) - 1; // -1, 0, 1
        
        // Wrapping boundary conditions
        current_patch_x[i] = ((current_patch_x[i] - 1) % patch_dim) + 1;
        current_patch_y[i] = ((current_patch_y[i] - 1) % patch_dim) + 1;
        
        // Handle negative values (for C++ modulo behavior)
        if(current_patch_x[i] < 1) current_patch_x[i] += patch_dim;
        if(current_patch_y[i] < 1) current_patch_y[i] += patch_dim;
      }

      // Infection from patches (now handles decay during embryonation)
      for(int i = 0; i < n_mice; i++) {
        int x = current_patch_x[i] - 1; // Convert to 0-based
        int y = current_patch_y[i] - 1; // Convert to 0-based
        
        if(x >= 0 && x < patch_dim && y >= 0 && y < patch_dim) {
          double eggs_in_patch = patch_mat(y, x);
          
          // Apply catch-up decay for the embryonation period 
          double viable_eggs = embryonation_survival(eggs_in_patch, decay_rate, embryonation_ticks);
          
          // double viable_eggs = eggs_in_patch;

          int new_infections = R::rbinom(round(viable_eggs), infectivity);
          L1_ages[i][0] += new_infections;
          L1[i] = std::accumulate(L1_ages[i].begin(), L1_ages[i].end(), 0.0);
        }
      }
     
      }

    // Egg decay in patches using binomial survival. Update: moved this outside of movement loop, as decay was being applied _speed_ number of times rather than per-tick
        for(int i = 0; i < patchmat_temp.n_rows; i++) {
          for(int j = 0; j < patchmat_temp.n_cols; j++) {
            int current_eggs = (int)round(patchmat_temp(i,j));
            if(current_eggs > 0) {
              // Number of eggs that survive (each with probability 1 - decay_rate)
              patchmat_temp(i,j) = R::rbinom(current_eggs, 1.0 - decay_rate);
            } else {
              patchmat_temp(i,j) = 0;
            }
          }
        } 

    // Store patch state in rolling window (for simulation)
    patch_history.push_back(patchmat_temp);
    // Keep only the last embryonation_ticks + 1 entries
    while(patch_history.size() > (size_t)(embryonation_ticks + 1)) {
      patch_history.pop_front();
    }
    
    // Store patch state for output (separate storage at specified frequency)
    if(store_patch_history && (t % patch_output_every == 0 || t == ntick)) {
      patch_output.push_back(patchmat_temp);
    }
    
    // Immune response updates
    int current_n_mice = mouse_mat.nrows();
    for(int i = 0; i < current_n_mice; i++) {
      double old_Th1 = Th1[i];
      double old_Th2 = Th2[i];
      
      // Th1 update: note that there's an implicit 1-tick lag here, where Th is reacting to the PREVIOUS tick's worm mass
      Th1[i] = old_Th1 + b1 + 
               c1 * worm_mass[i] / (C1 + worm_mass[i]) +
               s1 * pow(old_Th1, p) / (pow(S1, p) + pow(old_Th1, p)) *
               pow(I12, q) / (pow(I12, q) + pow(old_Th2, q)) -
               apop1 * old_Th1;
               // R::rbinom(old_Th1, apop1);
      
      // Th2 update: note that there's an implicit 1-tick lag here, where Th is reacting to the PREVIOUS tick's worm mass  
      Th2[i] = old_Th2 + b2 +
               c2 * worm_mass[i] / (C2 + worm_mass[i]) +
               s2 * pow(old_Th2, p) / (pow(S2, p) + pow(old_Th2, p)) *
               pow(I21, q) / (pow(I21, q) + pow(old_Th1, q)) -
               apop2 * old_Th2;
               // R::rbinom(old_Th2, apop2);
    }
    
    mouse_mat["Th1"] = Th1;
    mouse_mat["Th2"] = Th2;

// Worm development: aging and molting
current_n_mice = mouse_mat.nrows();

for(int i = 0; i < current_n_mice; i++) {

  // ---------- L4 -> Adult ----------
  double molt_prob_L4 = exp(-ml4 * Th2[i]);
  double L4_ready = L4_ages[i][(int)molt_L4 - 1];
  int L4_molting = R::rbinom(round(L4_ready), molt_prob_L4);
  adult_worms[i] += L4_molting;

  // Age L4s (shift right)
  for(int day = (int)molt_L4 - 1; day > 0; day--) {
    L4_ages[i][day] = L4_ages[i][day - 1];
  }
  L4_ages[i][0] = 0.0;  // will receive new L4 from L3

  // ---------- L3 -> L4 ----------
  double molt_prob_L3 = exp(-ml3 * Th2[i]);
  double L3_ready = L3_ages[i][(int)molt_L3 - 1];
  int L3_molting = R::rbinom(round(L3_ready), molt_prob_L3);
  L4_ages[i][0] += L3_molting;  // accumulate new L4s

  // Age L3s
  for(int day = (int)molt_L3 - 1; day > 0; day--) {
    L3_ages[i][day] = L3_ages[i][day - 1];
  }
  L3_ages[i][0] = 0.0;  // will receive new L3 from L2

  // ---------- L2 -> L3 ----------
  double L2_ready = L2_ages[i][(int)molt_L2 - 1];
  int L2_molting = (int)round(L2_ready);  
  L3_ages[i][0] += L2_molting;

  // Age L2s
  for(int day = (int)molt_L2 - 1; day > 0; day--) {
    L2_ages[i][day] = L2_ages[i][day - 1];
  }
  L2_ages[i][0] = 0.0;  // will receive new L2 from L1

  // ---------- L1 -> L2 ----------
  double L1_ready = L1_ages[i][(int)molt_L1 - 1];
  int L1_molting = (int)round(L1_ready);
  L2_ages[i][0] += L1_molting;

  // Age L1s
  for(int day = (int)molt_L1 - 1; day > 0; day--) {
    L1_ages[i][day] = L1_ages[i][day - 1];
  }
  L1_ages[i][0] = 0.0;  // will receive new infections

  // ---------- Update stage totals ----------
  L1[i] = std::accumulate(L1_ages[i].begin(), L1_ages[i].end(), 0.0);
  L2[i] = std::accumulate(L2_ages[i].begin(), L2_ages[i].end(), 0.0);
  L3[i] = std::accumulate(L3_ages[i].begin(), L3_ages[i].end(), 0.0);
  L4[i] = std::accumulate(L4_ages[i].begin(), L4_ages[i].end(), 0.0);
  
  
  // // Apply mortality to current populations (after development)
  // /// No evidence that L1 & L2 are killed; assume no mortality for now
  // // // L1 immune mortality
  // // if(L1[i] > 0) {
  // //   int L1_deaths = R::rbinom(round(L1[i]), Th2[i]/(im_mort_larvae + Th2[i]));
  // //   L1[i] -= L1_deaths;
  // // }
  
  // // L2 immune mortality
  // if(L2[i] > 0) {
  //   // int L2_deaths = R::rbinom(round(L2[i]), Th2[i]/(im_mort_larvae + Th2[i]));
  //   int L2_deaths = R::rbinom(round(L2[i]), 1/(1+exp(-0.1 * (Th2[i]-im_mort_larvae))));    
  //   L2[i] -= L2_deaths;
  // }
  
  // // L3 immune mortality
  // if(L3[i] > 0) {
  //   // int L3_deaths = R::rbinom(round(L3[i]), Th2[i]/(im_mort_larvae + Th2[i]));
  //   int L3_deaths = R::rbinom(round(L3[i]), 1/(1+exp(-0.1 * (Th2[i]-im_mort_larvae))));
  //   L3[i] -= L3_deaths;
  // }

  // // // L4 immune mortality
  // // if(L4[i] > 0) {
  // //   // int L4_immune_deaths = R::rbinom(round(L4[i]), Th2[i]/(im_mort_adult + Th2[i]));
  // //   int L4_immune_deaths = R::rbinom(round(L4[i]), 1/(1+exp(-0.1 * (Th2[i]-im_mort_adult))));    
  // //   L4[i] -= L4_immune_deaths;
    
  // //   if(L4[i] > 0) {
  // //     int L4_natural_deaths = R::rbinom(round(L4[i]), 1.0/death_L4);
  // //     L4[i] -= L4_natural_deaths;
  // //   }
  // // }
  
  // // L4 immune + natural mortality
  // if(L4[i] > 0) {
  //   double p_immune  = 1.0/(1.0+exp(-0.1 * (Th2[i]-im_mort_adult)));
  //   double p_natural = 1.0/death_L4;
  //   double p_death   = 1.0 - (1.0 - p_immune) * (1.0 - p_natural);

  //   int L4_deaths = R::rbinom(round(L4[i]), p_death);
  //   L4[i] -= L4_deaths;
  // }

  // // Adult immune + natural mortality
  // if(adult_worms[i] > 0) {
  //   // int adult_immune_deaths = R::rbinom(round(adult_worms[i]), Th2[i]/(im_mort_adult + Th2[i]));
  //   int adult_immune_deaths = R::rbinom(round(adult_worms[i]), 1/(1+exp(-0.1 * (Th2[i]-im_mort_adult))));    
  //   adult_worms[i] -= adult_immune_deaths;
    
  //   if(adult_worms[i] > 0) {
  //     int adult_natural_deaths = R::rbinom(round(adult_worms[i]), 1.0/death_adult);
  //     adult_worms[i] -= adult_natural_deaths;
  //   }
  // }
  
  // Adult immune + natural mortality
  if(adult_worms[i] > 0) {
    double p_immune  = 1.0 / (1.0 + exp(-0.1 * (Th2[i] - im_mort_adult)));
    double p_natural = 1.0 / death_adult;
    double p_death   = 1.0 - (1.0 - p_immune) * (1.0 - p_natural);
    
    int adult_deaths   = R::rbinom(round(adult_worms[i]), p_death);
    adult_worms[i]    -= adult_deaths;
  }

  //   // Proportionally reduce age classes
  // // L2 mortality - apply proportionally to all age classes
  // double old_L2_total = std::accumulate(L2_ages[i].begin(), L2_ages[i].end(), 0.0);
  // if(old_L2_total > 0 && L2[i] < old_L2_total) {
  //   double survival_fraction = L2[i] / old_L2_total;
  //   for(int day = 0; day < molt_L2; day++) {
  //     L2_ages[i][day] *= survival_fraction;
  //   }
  // }

  // // Proportionally reduce age classes
  // // L3 mortality - apply proportionally to all age classes
  // double old_L3_total = std::accumulate(L3_ages[i].begin(), L3_ages[i].end(), 0.0);
  // if(old_L3_total > 0 && L3[i] < old_L3_total) {
  //   double survival_fraction = L3[i] / old_L3_total;
  //   for(int day = 0; day < molt_L3; day++) {
  //     L3_ages[i][day] *= survival_fraction;
  //   }
  // }
  
  // // L4 mortality - apply proportionally
  // double old_L4_total = std::accumulate(L4_ages[i].begin(), L4_ages[i].end(), 0.0);
  // if(old_L4_total > 0 && L4[i] < old_L4_total) {
  //   double survival_fraction = L4[i] / old_L4_total;
  //   for(int day = 0; day < molt_L4; day++) {
  //     L4_ages[i][day] *= survival_fraction;
  //   }
  // }

  // L2 mortality - multinomial draw across age classes (distributes deaths randomly across age classes)
if(L2[i] > 0) {
  int L2_deaths = R::rbinom(round(L2[i]), 1.0/(1.0+exp(-0.1 * (Th2[i]-im_mort_larvae))));
  int remaining_deaths = L2_deaths;
  double remaining_worms = L2[i];
  for(int day = 0; day < molt_L2 && remaining_deaths > 0; day++) {
    if(remaining_worms <= 0) break;
    int deaths_this_class = R::rbinom(
      round(L2_ages[i][day]),
      (double)remaining_deaths / remaining_worms
    );
    deaths_this_class = std::min(deaths_this_class, (int)round(L2_ages[i][day]));
    L2_ages[i][day] -= deaths_this_class;
    remaining_deaths -= deaths_this_class;
    remaining_worms  -= round(L2_ages[i][day]) + deaths_this_class;
  }
  L2[i] = std::accumulate(L2_ages[i].begin(), L2_ages[i].end(), 0.0);
}

// L3 mortality - multinomial draw across age classes
if(L3[i] > 0) {
  int L3_deaths = R::rbinom(round(L3[i]), 1.0/(1.0+exp(-0.1 * (Th2[i]-im_mort_larvae))));
  int remaining_deaths = L3_deaths;
  double remaining_worms = L3[i];
  for(int day = 0; day < molt_L3 && remaining_deaths > 0; day++) {
    if(remaining_worms <= 0) break;
    int deaths_this_class = R::rbinom(
      round(L3_ages[i][day]),
      (double)remaining_deaths / remaining_worms
    );
    deaths_this_class = std::min(deaths_this_class, (int)round(L3_ages[i][day]));
    L3_ages[i][day] -= deaths_this_class;
    remaining_deaths -= deaths_this_class;
    remaining_worms  -= round(L3_ages[i][day]) + deaths_this_class;
  }
  L3[i] = std::accumulate(L3_ages[i].begin(), L3_ages[i].end(), 0.0);
}

// L4 mortality - multinomial draw across age classes
if(L4[i] > 0) {
  double p_immune  = 1.0/(1.0+exp(-0.1 * (Th2[i]-im_mort_adult)));
  double p_natural = 1.0/death_L4;
  double p_death   = 1.0 - (1.0 - p_immune) * (1.0 - p_natural);
  int L4_deaths = R::rbinom(round(L4[i]), p_death);
  int remaining_deaths = L4_deaths;
  double remaining_worms = L4[i];
  for(int day = 0; day < molt_L4 && remaining_deaths > 0; day++) {
    if(remaining_worms <= 0) break;
    int deaths_this_class = R::rbinom(
      round(L4_ages[i][day]),
      (double)remaining_deaths / remaining_worms
    );
    deaths_this_class = std::min(deaths_this_class, (int)round(L4_ages[i][day]));
    L4_ages[i][day] -= deaths_this_class;
    remaining_deaths -= deaths_this_class;
    remaining_worms  -= round(L4_ages[i][day]) + deaths_this_class;
  }
  L4[i] = std::accumulate(L4_ages[i].begin(), L4_ages[i].end(), 0.0);
}

  // Ensure non-negative values
  if(L1[i] < 0) L1[i] = 0;
  if(L2[i] < 0) L2[i] = 0;
  if(L3[i] < 0) L3[i] = 0;
  if(L4[i] < 0) L4[i] = 0;
  // if(adult_worms[i] < 0) adult_worms[i] = 0; 
  if(adult_worms[i] < 0.5) adult_worms[i] = 0; // Round down adults if less than 0.5 remaining
    

    // Update worm mass (leaving as stair-stepped mass increase rather than smooth for large sim; outcomes not impacted)
//     worm_mass[i] = 1.1 * (L1[i] * mass_L1 + L2[i] * mass_L2  + L3[i] * mass_L3 + L4[i] * mass_L4 + adult_worms[i] * mass_adult);
// }

      // Update worm mass
    // New code reflects age-specific growth rather than per-stage growth

//     worm_mass[i] = 1.1 * (L1[i] * mass_L1 + L2[i] * mass_L2  + L3[i] * mass_L3 + L4[i] * mass_L4 + adult_worms[i] * mass_adult);

// }

    double worm_volume = 0.0;

    // L1 mass 
    worm_volume += L1[i] * mass_L1;

    // L2 mass: grows from mass_L1 to mass_L3 (exits at L3 starting mass)
    double L2_increment = (mass_L3 - mass_L1) / molt_L2;
    for(int a = 0; a < molt_L2; a++) {
        worm_volume += L2_ages[i][a] * (mass_L1 + a * L2_increment);
    }

    // L3 mass: grows from mass_L3 to mass_L4 (exits at L4 starting mass)
    double L3_increment = (mass_L4 - mass_L3) / molt_L3;
    for(int a = 0; a < molt_L3; a++) {
        worm_volume += L3_ages[i][a] * (mass_L3 + a * L3_increment);
    }

    // L4 mass: grows from mass_L4 to mass_adult (exits at adult starting mass)
    double L4_increment = (mass_adult - mass_L4) / molt_L4;
    for(int a = 0; a < molt_L4; a++) {
        worm_volume += L4_ages[i][a] * (mass_L4 + a * L4_increment);
    }

    // Adult mass: full mass immediately
    worm_volume += adult_worms[i] * mass_adult;

    // Convert volume → mass
    worm_mass[i] = 1.1 * worm_volume;
  }
    
    // Write updated worm counts back to mouse_mat
    // Without this, egg deposition uses stale adult_worms values from many ticks ago
    mouse_mat["L1"] = L1;
    mouse_mat["L2"] = L2;
    mouse_mat["L3"] = L3;
    mouse_mat["L4"] = L4;
    mouse_mat["adult_worms"] = adult_worms;
    mouse_mat["worm_mass"] = worm_mass;
    
    // Mouse death and aging
    IntegerVector age_ticks = mouse_mat["age_ticks"];
    LogicalVector survivors(age_ticks.size(), true);

    for(int i = 0; i < age_ticks.size(); i++) {
      age_ticks[i]++;
      // Random death
      if(R::rbinom(1, 1.0 - (1.0 - 1.0/mouse_lifespan) * (1.0 - worm_mass[i]/(virulence_halfsat + worm_mass[i]))) == 1 || age_ticks[i] >= mouse_lifespan) {
        survivors[i] = false;
      }
    }

    // Filter mouse matrix to keep only survivors 
    if(!is_true(all(survivors))) {
      mouse_mat = subset_df(mouse_mat, survivors);
      // subset age-structured vectors to keep only survivors: otherwise, the vectors get misaligned
      std::vector<std::vector<double>> new_L1_ages;
      std::vector<std::vector<double>> new_L2_ages;
      std::vector<std::vector<double>> new_L3_ages;
      std::vector<std::vector<double>> new_L4_ages;

      new_L1_ages.reserve(mouse_mat.nrows());
      new_L2_ages.reserve(mouse_mat.nrows());
      new_L3_ages.reserve(mouse_mat.nrows());
      new_L4_ages.reserve(mouse_mat.nrows());

      for (int i = 0; i < survivors.size(); i++) {
          if (survivors[i]) {
              new_L1_ages.push_back(L1_ages[i]);
              new_L2_ages.push_back(L2_ages[i]);
              new_L3_ages.push_back(L3_ages[i]);
              new_L4_ages.push_back(L4_ages[i]);
          }
      }

      L1_ages = std::move(new_L1_ages);
      L2_ages = std::move(new_L2_ages);
      L3_ages = std::move(new_L3_ages);
      L4_ages = std::move(new_L4_ages);
      L1 = mouse_mat["L1"];
      L2 = mouse_mat["L2"];
      L3 = mouse_mat["L3"];
      L4 = mouse_mat["L4"];
      adult_worms = mouse_mat["adult_worms"];
      age_ticks = mouse_mat["age_ticks"];
      Th1 = mouse_mat["Th1"];
      Th2 = mouse_mat["Th2"];
      worm_mass = mouse_mat["worm_mass"];
    }
    
    // Mouse births
int current_pop = mouse_mat.nrows();
if(current_pop > 0) {
  int potential_births = R::rbinom(round(current_pop/2.0), mouse_birthrate);
  int births = round(potential_births * (1.0 - double(current_pop)/K));
  if(births < 0) births = 0;
  
  if(births > 0) {
    // Create birth data
    IntegerVector birth_ids(births);
    IntegerVector birth_x(births);
    IntegerVector birth_y(births);
    IntegerVector birth_Th1(births);
    
    for(int i = 0; i < births; i++) {
      birth_ids[i] = (t-1) * 1000 + i + 1; // Simple ID generation
      birth_x[i] = (int)(R::runif(0, patch_dim)) + 1;
      birth_y[i] = (int)(R::runif(0, patch_dim)) + 1;
      // birth_Th1[i] = (int)(R::runif(0, 200)) + 1; // this was the initial dummy value used to test the sims
      // birth_Th1[i] = (int)(R::runif(50, 150)); // units = thousands of cells in MLN
      birth_Th1[i] = 0;
    }
    
    DataFrame birth_mat = DataFrame::create(
      Named("mouseID") = birth_ids,
      Named("tick") = IntegerVector(births, t-1),
      Named("current_patch_x") = birth_x,
      Named("current_patch_y") = birth_y,
      Named("L1") = NumericVector(births, 0.0),
      Named("L2") = NumericVector(births, 0.0),
      Named("L3") = NumericVector(births, 0.0),
      Named("L4") = NumericVector(births, 0.0),
      Named("adult_worms") = NumericVector(births, 0.0),
      Named("age_ticks") = IntegerVector(births, 0),
      Named("speed") = IntegerVector(births, speed),
      Named("Th1") = birth_Th1,
      Named("Th2") = NumericVector(births, 0.0),
      Named("worm_mass") = NumericVector(births, 0.0)
    );
    
  // Add empty age vectors for new births
  for(int i = 0; i < births; i++) {
    L1_ages.push_back(std::vector<double>(molt_L1, 0.0));
    L2_ages.push_back(std::vector<double>(molt_L2, 0.0));
    L3_ages.push_back(std::vector<double>(molt_L3, 0.0));
    L4_ages.push_back(std::vector<double>(molt_L4, 0.0));
  }

    // // Calculate Th2 for new births (keep commented out for later use in single-dose simulations)
    // NumericVector birth_Th1_num = as<NumericVector>(birth_mat["Th1"]);
    // NumericVector birth_Th2 = birth_mat["Th2"];
    // NumericVector birth_th2_ratios = bounded_ratio_cpp(births, Th2_bias, Th2_bias_variance, 0.0, max_Th2_bias);
    // for(int i = 0; i < births; i++) {
    //   birth_Th2[i] = round(birth_Th1_num[i] * birth_th2_ratios[i]);
    // }
    
    // Combine with existing mice
    mouse_mat = rbind_df(mouse_mat, birth_mat);
    
    // Update all vectors including holding bins
    L1 = mouse_mat["L1"];
    L2 = mouse_mat["L2"];
    L3 = mouse_mat["L3"];
    L4 = mouse_mat["L4"];
    adult_worms = mouse_mat["adult_worms"];
    age_ticks = mouse_mat["age_ticks"];
    Th1 = mouse_mat["Th1"];
    Th2 = mouse_mat["Th2"];
    worm_mass = mouse_mat["worm_mass"];
    // Note: holding bins are automatically included since they're in the DataFrame
  }
}

    // Update tick counter
    IntegerVector tick = mouse_mat["tick"];
    for(int i = 0; i < tick.size(); i++) {
      tick[i] = t;
    }
    
    // Add to mouse logger
    if(t % output_every == 0 || t == ntick) {
      out_mousemat.push_back(clone(mouse_mat));
    }

  }
  
  // Build result list
  List result = List::create(
    Named("mouse_output") = out_mousemat,
    Named("final_mouse_state") = mouse_mat,
    Named("final_patch_state") = wrap(patch_mat)
  );

  // Add patch output if requested
  if(store_patch_history) {
    List out_patchmat_list(patch_output.size());
    for(int i = 0; i < (int)patch_output.size(); i++) {
      out_patchmat_list[i] = wrap(patch_output[i]);
    }
    result["patch_output"] = out_patchmat_list;
  }

  return result;
}
