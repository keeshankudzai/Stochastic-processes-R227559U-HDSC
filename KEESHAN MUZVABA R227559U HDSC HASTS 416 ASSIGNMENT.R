#Stochastic Processes HASTS 416 ASSIGNMENT

#A1
#a)

library(markovchain)
library(diagram)
library(ggplot2)
library(expm)
P <- matrix(c(
  1.0, 0, 0 ,   0,   0,
  0.5,   0 , 0 , 0,   0.5,
  0.2,   0,   0 , 0 , 0.8,
  0,   0,  1.0 ,   0,   0,
  0,   0,   0,  1.0 ,   0
), nrow = 5, byrow = TRUE)

# Create markovchain object
mc <- new("markovchain", states = as.character(1:5), transitionMatrix = P, name = "MC")

# Plot
plot(mc)



# Classification
print(summary(mc))           
recurrentClasses(mc)          
transientClasses(mc)          

# Absorbing states: rows where diagonal = 1
absorbing <- which(diag(P) == 1)
cat("Absorbing states:", absorbing, "\n")

# Reflective states: non‑absorbing states with self‑loop > 0
reflective <- which(diag(P) > 0 & diag(P) != 1)
cat("Reflective states (with self‑loop):", reflective, "\n")

#b)
set.seed(123)                     
start_state <- sample(1:5, 1)     
n_steps <- 30                     

# Simulate three trajectories
traj1 <- rmarkovchain(n = n_steps, object = mc, t0 = as.character(start_state))
traj2 <- rmarkovchain(n = n_steps, object = mc, t0 = as.character(start_state))
traj3 <- rmarkovchain(n = n_steps, object = mc, t0 = as.character(start_state))

# Plot trajectories (as state vs time)
df <- data.frame(
  time = rep(1:n_steps, 3),
  state = c(traj1, traj2, traj3),
  traj = rep(1:3, each = n_steps)
)
ggplot(df, aes(x = time, y = state, color = factor(traj))) +
  geom_line() + geom_point(size = 0.8) +
  labs(y = "State", title = "Three trajectories of the Markov chain") +
  theme_minimal()

# Plot trajectories (as state vs time)
df <- data.frame(
  time = rep(1:n_steps, 3),
  state = c(traj1, traj2, traj3),
  traj = rep(1:3, each = n_steps)
)
ggplot(df, aes(x = time, y = state, color = factor(traj))) +
  geom_line() + geom_point(size = 0.8) +
  labs(y = "State", title = "Three trajectories of the Markov chain") +
  theme_minimal()

#c)
steadyStates(mc)

#d)
# Choose an initial distribution (e.g., uniform)
init_dist <- rep(1/5, 5)
n_max <- 30
dist_over_time <- matrix(NA, nrow = n_max+1, ncol = 5)
dist_over_time[1,] <- init_dist

# Compute distribution at each step
for (n in 1:n_max) {
  dist_over_time[n+1,] <- init_dist %*% (P %^% n)
}

# Plot each state's probability over time
df_conv <- data.frame(
  time = rep(0:n_max, each = 5),
  state = rep(1:5, n_max+1),
  prob = c(t(dist_over_time))
)
ggplot(df_conv, aes(x = time, y = prob, color = factor(state))) +
  geom_line() +
  labs(y = "Probability", title = "Convergence to steady-state") +
  theme_minimal()



#A2
#a)
P2<- matrix(c(
  0,1,0,0,0,0,0,
  1,0,0,0,0,0,0,
  0,0,0,0.4,0.2,0.2,0.2,
  0,0,0,0,0.2,0.4,0.4,
  0.3,0,0,0.1,0.3,0.1,0.2,
  0,0,0,0.2,0.2,0.3,0.3,
  0,0,0,0.5,0.2,0.2,0.1
), byrow=TRUE, nrow=7)

mc2 <- new("markovchain", states = as.character(1:7), transitionMatrix = P2, name = "MC2")

# Plot
plot(mc2,package= "diagram")

#b)
# Classification
print(summary(mc2))            
recurrentClasses(mc2)         
transientClasses(mc2)

# Absorbing states from the package
absorbing_states <- which(diag(P2) == 1)
cat("Absorbing states:", absorbing_states, "\n")

# Reflecting states 
self_loop <- which(diag(P2) > 0 & diag(P2) < 1)
cat("Reflective states (self-loop):", self_loop, "\n")

#c)

set.seed(123)                     
start_state <- sample(1:7, 1)     
n_steps <- 15                     

# Simulate two trajectories
traj1 <- rmarkovchain(n = n_steps, object = mc2, t0 = as.character(start_state))
traj2 <- rmarkovchain(n = n_steps, object = mc2, t0 = as.character(start_state))


# Plot trajectories (as state vs time)
df <- data.frame(
  time = rep(1:n_steps, 2),
  state = c(traj1, traj2),
  traj = rep(1:2, each = n_steps)
)
ggplot(df, aes(x = time, y = state, color = factor(traj))) +
  geom_line() + geom_point(size = 0.8) +
  labs(y = "State", title = "Three trajectories of the Markov chain") +
  theme_minimal()

# Plot trajectories (as state vs time)
df <- data.frame(
  time = rep(1:n_steps, 2),
  state = c(traj1, traj2),
  traj = rep(1:2, each = n_steps)
)
ggplot(df, aes(x = time, y = state, color = factor(traj))) +
  geom_line() + geom_point(size = 0.8) +
  labs(y = "State", title = "Three trajectories of the Markov chain") +
  theme_minimal()


# Plot trajectories (as state vs time)
dframe <- data.frame(
  time = rep(1:n_steps, 2),
  state = c(traj1, traj2),
  traj = rep(1:2, each = n_steps)
)
ggplot(dframe, aes(x = time, y = state, color = factor(traj))) +
  geom_line() + geom_point(size = 0.8) +
  labs(y = "State", title = "Two trajectories of the Markov chain") +
  theme_minimal()

#d)
steadyStates(mc2)




#A3
#a)Distribution of states at 6pm

P1 <- matrix(c(
  0.4,0.4,0.2,
  0.3,0.4,0.2,
  0,0.1,0.9
), byrow=TRUE, nrow=3)

P2 <- matrix(c(
  0.1,0.5,0.4,
  0.1,0.3,0.6,
  0,0.1,0.9
), byrow=TRUE, nrow=3)

# Initial distribution at 1 PM
pi_start <- c(1, 0, 0)

# After 9 steps under P1 (1–4 PM)
pi_4pm <- pi_start %*% (P1 %^% 9)

# After 6 steps under P2 (4–6 PM)
pi_6pm <- pi_4pm %*% (P2 %^% 6)

pi_6pm

#b)10 000 trajectories

set.seed(123)
n_sim <- 10000
steps1 <- 9
steps2 <- 6
total_steps <- steps1 + steps2

# Function to simulate one trajectory
simulate_traffic <- function() {
  state <- 1   # start = light
  # First 9 steps using P1
  for (t in 1:steps1) {
    state <- sample(1:3, size = 1, prob = P1[state, ])
  }
  # Next 6 steps using P2
  for (t in 1:steps2) {
    state <- sample(1:3, size = 1, prob = P2[state, ])
  }
  return(state)
}

# Run simulations
final_states <- replicate(n_sim, simulate_traffic())

# Empirical distribution
empirical_dist <- table(final_states) / n_sim
names(empirical_dist) <- c("light", "heavy", "jammed")
print(empirical_dist)

# Compare with theoretical
print(pi_6pm)

#COMMENTS 
#A1 b) The simulated trajectories show that, irrespective of the initial state, the Markov chain eventually enters state S1 and remains there permanently. This indicates that S1 is an absorbing state, while all other states are transient. The paths may differ initially, but they all converge to S1, demonstrating that the long-run behaviour of the chain is completely dominated by the absorbing state.
    #c)chain is not erodic because it is irreducible
#A2c)The simulation diagrams reveal two distinct long-run behaviours depending on the initial state. If the chain starts in states S1 or S2, it remains confined to these states and alternates between them, reflecting their periodic nature. If the chain starts in any of the states S3 to S7, it remains within this group and moves randomly among them. This demonstrates the existence of two separate recurrent classes, with no transitions between them. Consequently, the long-run behaviour of the chain depends on the initial state.
#d)chain is not ergodic




