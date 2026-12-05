#######MATH5593 Differential Equations with Dr. Micah Thornton#############
#######Chaos Theory Project - Double Pendulum Simulation & Analysis in R###
#######by D. Hademenos, M.Ed.##############################################
#Make sure you have the following packages installed and called: "deSolve", "ggplot2", "viridis", "dplyr"
#commented out after install...install.packages(c("deSolve", "ggplot2", "viridis", "dplyr"))
library(deSolve)
library(ggplot2)
library(viridis)
library(dplyr)
#to run watchable simulation
#commented out after install...install.packages(c("gganimate", "gifski"))
library(gganimate)
library(gifski)

# ==========================================
# 1. DEFINE THE ODE SYSTEM
# ==========================================
#Assumptions
#this section assumes a set of idealized physical conditions derived from classical Lagrangian mechanics...
#...an idealized mechanical system of rigid, massless rods with zero friction or drag and flat 2D motion...
#...mathematical reduction to first order state space reduction (i.e., assumes the physical system's two coupled second-order differential equations...
#......(for theta_1 and theta_2) have been transformed into a system of four first-order differential equations)
#...and assumes it will be passed to an ODE solver function, thus adheres to the strict signature expected by R solvers.
#This section, then, acts as the derivative evaluator, unpacks the environment, computes intermediate trig terms, and calcs non-linear angular accelerations.
#This then provides an output structure, state vector mapping, and the "engine" that runs through the numerical integration algorithms.
double_pendulum_ode <- function(t, state, params) {
  with(as.list(c(state, params)), {
    d_theta <- theta1 - theta2
    
    # Common denominator term
    denom <- 2 * m1 + m2 - m2 * cos(2 * theta1 - 2 * theta2)
    
    # Angular accelerations (domega1/dt and domega2/dt)
    domega1 <- (-g * (2 * m1 + m2) * sin(theta1) - 
                  m2 * g * sin(theta1 - 2 * theta2) - 
                  2 * sin(d_theta) * m2 * (omega2^2 * l2 + omega1^2 * l1 * cos(d_theta))) / 
      (l1 * denom)
    
    domega2 <- (2 * sin(d_theta) * (omega1^2 * l1 * (m1 + m2) + 
                                      g * (m1 + m2) * cos(theta1) + 
                                      omega2^2 * l2 * m2 * cos(d_theta))) / 
      (l2 * denom)
    
    return(list(c(omega1, omega2, domega1, domega2)))
  })
}

# Parameters
params <- c(m1 = 1, m2 = 1, l1 = 1, l2 = 1, g = 9.81)

# ==========================================
# 2. SENSITIVE DEPENDENCE (BUTTERFLY EFFECT)
# ==========================================
#This section assumes continuous dependence and chaos criterion , infinitesimal perturbation (10^-4 radians), and numerical solvability.
#This section establishes the time grid, runs parallel simulations, computes trajectory divergence, and then renders a semi-log visual...
#...plotting time on the x-axis against physical separation on a logarithmic y-axis.
#This section, then, provides primary visual proof of chaos demonstrating the Butterfly Effect. On a semi-log scale...
#...phase 1 (exp growth): the line trends upward for several seconds corresponding directly to the Maximum Lyapunov Exponent, lambda.
#...phase 2 (saturation): eventually the curve flattens because angles exist in a bounded physical phase space.
#Finally, this shows that long-term forecasting for a double pendulum is practically impossible. Even with a starting angle measured with 99.99% accuracy...
#...the unmeasured 0.01% error completely dominates and destroys the prediction within just 10-15 seconds.
times <- seq(0, 30, by = 0.02)

# Pendulum A
init_A <- c(theta1 = pi/2, theta2 = pi/2, omega1 = 0, omega2 = 0)
out_A <- as.data.frame(ode(y = init_A, times = times, func = double_pendulum_ode, parms = params))

# Pendulum B (Perturbed by 10^-4 radians)
init_B <- c(theta1 = pi/2 + 1e-4, theta2 = pi/2, omega1 = 0, omega2 = 0)
out_B <- as.data.frame(ode(y = init_B, times = times, func = double_pendulum_ode, parms = params))

# Calculate trajectory divergence delta(t)
divergence <- data.frame(
  time = times,
  delta_theta1 = abs(out_A$theta1 - out_B$theta1),
  log_delta = log(pmax(abs(out_A$theta1 - out_B$theta1), 1e-16)) # Avoid log(0)
)

# Plotting Trajectory Divergence
ggplot(divergence, aes(x = time, y = delta_theta1)) +
  geom_line(color = "firebrick", size = 0.8) +
  scale_y_log10() +
  labs(title = "Sensitive Dependence on Initial Conditions",
       subtitle = "Divergence between trajectories with Delta_theta1(0) = 0.0001 rad",
       x = "Time (seconds)", y = "|theta1_A(t) - theta1_B(t)| (log scale)") +
  theme_minimal()

# ==========================================
# 3. POINCARÉ SECTION (STRANGE ATTRACTOR)
# ==========================================
#This section assumes...
#...that dimension reduction of phase space from a 4D state space (theta 1 and 2, and omega 1 and 2), that energy conservation restrict motion to a 3D manifold, ...
#......and that this code can take a 2D cross-sectional slide through that 3D surface revealing the geometric structure of trajectories without losing critical information.
#...and that a 2,000 second integration run with 200,000 discrete time steps is long enough to provide a statistically dense sampling of the phase space.
#This section runs high-resolution (delta t = 0.01second over 2,000 seconds) integration, angular wrapping, event detection, and subsampling and rendering.
#This section, then, provides disambiguation between order and chaos and continuous to discrete transformation. Further...
#...the Poincare plot displays a complex, scattered "cloud" of points punctuated by structured voids (i.e., resonance islands) - qualitative proof of ...
#......phase-space mixing and dynamic chaos.
# Run a long trajectory with high temporal resolution
long_times <- seq(0, 2000, by = 0.01)
long_out <- as.data.frame(ode(y = init_A, times = long_times, func = double_pendulum_ode, parms = params))

# Wrap theta1 and theta2 into [-pi, pi] for continuous phase plane plotting
long_out$theta1_wrapped <- (long_out$theta1 + pi) %% (2 * pi) - pi
long_out$theta2_wrapped <- (long_out$theta2 + pi) %% (2 * pi) - pi

# Extract points where top pendulum passes through zero (theta1 = 0 with omega1 > 0)
crossing_indices <- which(long_out$theta1_wrapped[-1] * long_out$theta1_wrapped[-length(long_out$theta1_wrapped)] < 0 & 
                            long_out$omega1[-1] > 0)

poincare_section <- long_out[crossing_indices, ]

# Plot Poincaré Section
ggplot(poincare_section, aes(x = theta2_wrapped, y = omega2)) +
  geom_point(size = 0.4, alpha = 0.6, color = "darkblue") +
  labs(title = "Poincaré Section of the Double Pendulum",
       subtitle = "Cross-section at theta1 = 0 (omega1 > 0)",
       x = "theta2 (radians)", y = "omega2 (rad/s)") +
  theme_minimal()

# =========================================================
# 4. VISUAL 1: FLIP-TIME FRACTAL MAP
# =========================================================
#This section assumes...
#...basins of attraction, and that a pendulum rotating a full 360 degrees, or "flip", has crossed an energy barrier
#...bounded observation window cutoff at t = 20 seconds
#...discrete parameters space of 2D initial position with both pendulums released from rest
#This section defines the escape evaluator, builds the initial condition grid of 3,600 initial condition points from -pi to pi...
#......iterates across phase space, and renders a spatial heatmap indicating flips vs time.
#This section, then, provides, visual proof of fractal boundaries, and quantifies boundary instability (smooth vs rough color).
# Function to calculate time-to-first-flip for a given (theta1, theta2)
get_flip_time <- function(th1, th2, max_t = 20, dt = 0.05) {
  state <- c(theta1 = th1, theta2 = th2, omega1 = 0, omega2 = 0)
  times <- seq(0, max_t, by = dt)
  
  # Solve ODE
  out <- as.data.frame(ode(y = state, times = times, func = double_pendulum_ode, parms = params))
  
  # Find first index where either pendulum completes a full flip
  flipped_idx <- which(abs(out$theta1) > pi | abs(out$theta2) > pi)[1]
  
  if (is.na(flipped_idx)) {
    return(max_t) # Didn't flip within max_t
  } else {
    return(out$time[flipped_idx])
  }
}

# Create a grid of initial release angles
grid_res <- 60 # Increase to 150+ for publication/report quality (takes longer to run)
angle_grid <- expand.grid(
  th1 = seq(-pi, pi, length.out = grid_res),
  th2 = seq(-pi, pi, length.out = grid_res)
)

# Apply flip time function across the grid
angle_grid$flip_time <- mapply(get_flip_time, angle_grid$th1, angle_grid$th2)

# Plot the Fractal Map
ggplot(angle_grid, aes(x = th1, y = th2, fill = flip_time)) +
  geom_tile() +
  scale_fill_viridis_c(option = "magma", name = "Flip Time (s)") +
  labs(title = "Double Pendulum Flip-Time Fractal Map",
       subtitle = "Initial angles colored by time taken to execute a 360-degree loop",
       x = "Initial Theta 1 (rad)", y = "Initial Theta 2 (rad)") +
  theme_minimal() +
  coord_fixed()

# =========================================================
# 5. REAL-TIME MOTION SIMULATION: SENSITIVE DEPENDENCE GIF
# =========================================================
# Overlays Baseline Trajectory A (cyan) and Perturbed Trajectory B (+10^-4 rad, gold)
# over 22 seconds at 25 FPS (dt = 0.04s) for smooth, web-ready real-time playback.

sim_times <- seq(0, 22, by = 0.04)

# Solve both trajectories on the 25 FPS grid
sim_A <- as.data.frame(ode(y = init_A, times = sim_times, func = double_pendulum_ode, parms = params)) %>%
  mutate(
    system = "Baseline (theta1 = pi/2)",
    x0 = 0, y0 = 0,
    x1 = params["l1"] * sin(theta1),
    y1 = -params["l1"] * cos(theta1),
    x2 = x1 + params["l2"] * sin(theta2),
    y2 = y1 - params["l2"] * cos(theta2)
  )

sim_B <- as.data.frame(ode(y = init_B, times = sim_times, func = double_pendulum_ode, parms = params)) %>%
  mutate(
    system = "Perturbed (+0.0001 rad)",
    x0 = 0, y0 = 0,
    x1 = params["l1"] * sin(theta1),
    y1 = -params["l1"] * cos(theta1),
    x2 = x1 + params["l2"] * sin(theta2),
    y2 = y1 - params["l2"] * cos(theta2)
  )

# Build the Dual-Pendulum Animated GGPlot
anim_plot <- ggplot() +
  # Perturbed Pendulum B (Gold/Amber - drawn underneath)
  geom_segment(data = sim_B, aes(x = x0, y = y0, xend = x1, yend = y1, group = time),
               color = "#FFB000", alpha = 0.65, linewidth = 1.0) +
  geom_segment(data = sim_B, aes(x = x1, y = y1, xend = x2, yend = y2, group = time),
               color = "#FFB000", alpha = 0.65, linewidth = 1.0) +
  geom_point(data = sim_B, aes(x = x1, y = y1, group = time),
             color = "#FF7B00", size = 4, alpha = 0.8) +
  geom_point(data = sim_B, aes(x = x2, y = y2, group = time),
             color = "#FFB000", size = 5) +
  
  # Baseline Pendulum A (Cyan/White - drawn on top)
  geom_segment(data = sim_A, aes(x = x0, y = y0, xend = x1, yend = y1, group = time),
               color = "white", alpha = 0.85, linewidth = 1.1) +
  geom_segment(data = sim_A, aes(x = x1, y = y1, xend = x2, yend = y2, group = time),
               color = "white", alpha = 0.85, linewidth = 1.1) +
  geom_point(data = sim_A, aes(x = x1, y = y1, group = time),
             color = "#FF4B4B", size = 4) +
  geom_point(data = sim_A, aes(x = x2, y = y2, group = time),
             color = "#00FFFF", size = 5) +
  
  # Shared Fixed Pivot
  geom_point(aes(x = 0, y = 0), color = "grey85", size = 3.5) +
  
  # Plot Aesthetics
  coord_fixed(xlim = c(-2.2, 2.2), ylim = c(-2.2, 2.2)) +
  theme_dark() +
  theme(
    panel.background = element_rect(fill = "#111111"),
    plot.background = element_rect(fill = "#111111"),
    panel.grid = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    axis.title = element_blank(),
    plot.title = element_text(color = "white", size = 14, face = "bold"),
    plot.subtitle = element_text(color = "grey80", size = 10.5),
    plot.caption = element_text(color = "#00FFFF", size = 9.5, hjust = 0)
  ) +
  labs(
    title = "Sensitive Dependence in a Double Pendulum",
    subtitle = "Time: {sprintf('%.2f', frame_time)} s  |  Initial Difference: 0.0001 rad (0.0057°)",
    caption = "Cyan: Baseline Trajectory   |   Gold: Perturbed Trajectory (+0.0001 rad)"
  ) +
  transition_time(time) +
  shadow_wake(wake_length = 0.08, alpha = FALSE)

# Render and Save directly into your portfolio files/ folder
sim_animation <- animate(
  anim_plot,
  nframes = length(sim_times),
  fps = 25,
  width = 550,
  height = 550,
  renderer = gifski_renderer()
)

anim_save("files/chaos_pendulum.gif", sim_animation)

# =========================================================
# END
# =========================================================