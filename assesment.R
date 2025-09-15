l1 <- 100
l2 <- 200
l3 <- 300
l12 <- 100
l23 <- 100

lengths <- c(100, 200, 300, 100, 100)

mat <- cbind(c(1, 1, 0, 1, 0), 
             c(1, 1, 1, 1, 1), 
             c(0, 1, 1, 0, 1))

lengths %*% mat 

w <- 1000

counts <- c(60, 320, 420, 60, 140)

theta.hat <- c(1, 2, 3) / 10000

mat %*% theta.hat * lengths * w
LHS <- counts / (lengths * w)
lm.fit(mat, LHS)$coefficients

coef <- lm.fit(mat, LHS)$coefficients
theta1_hat <- coef[1]

theta1_hat
