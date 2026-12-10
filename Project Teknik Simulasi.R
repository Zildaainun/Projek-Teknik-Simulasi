# PROJECT AKHIR TEKNIK SIMULASI
## Jackknife & Bootstrap: Efisiensi Pembangkit Listrik Termal

### A. DATA 

x <- c(12.4,14.1,11.8,15.6,10.9,13.5,16.8,12.0,14.7,11.2,17.5,13.0,15.2,10.5,24.8)
y <- c(21.8,24.5,20.2,28.1,18.7,23.9,30.4,20.9,26.3,19.4,32.1,22.8,27.5,17.9,36.2)
data <- data.frame(x = x, y = y)
n <- nrow(data); B <- 2000

stat_ratio <- function(d) mean(d$y) / mean(d$x)
stat_risk  <- function(d) unname(quantile(d$x, 0.90))   


### B. TANTANGAN 1: MESIN RESAMPLING 

# (a) Jackknife leave-one-out (deterministik)
jackknife <- function(d, stat) {
  n <- nrow(d)
  theta_hat <- stat(d)
  # indeks negatif membuang baris ke-i, pasangan (x,y) tetap utuh
  theta_i <- sapply(1:n, function(i) stat(d[-i, , drop = FALSE]))
  theta_dot <- mean(theta_i)
  bias <- (n - 1) * (theta_dot - theta_hat)
  se <- sqrt((n - 1) / n * sum((theta_i - theta_dot)^2))
  list(theta_hat = theta_hat, theta_i = theta_i, theta_dot = theta_dot,
       bias = bias, se = se, theta_bc = theta_hat - bias)
}

# (b) Pairwise nonparametric bootstrap (stokastik)
bootstrap <- function(d, stat, B = 2000) {
  set.seed(2026)
  n <- nrow(d)
  theta_hat <- stat(d)
  theta_b <- replicate(B, stat(d[sample(n, n, replace = TRUE), , drop = FALSE]))
  bias <- mean(theta_b) - theta_hat
  list(theta_hat = theta_hat, theta_b = theta_b,
       bias = bias, se = sd(theta_b), theta_bc = theta_hat - bias)
}


### C. TANTANGAN 2: BIAS, SE, KOREKSI, MSE 

jk <- jackknife(data, stat_ratio)
bs <- bootstrap(data, stat_ratio, B)

tabel_estimasi <- data.frame(
  Metode = c("Jackknife", "Bootstrap"),
  Theta_hat = jk$theta_hat,
  Bias = c(jk$bias, bs$bias),
  SE = c(jk$se, bs$se),
  Terkoreksi = c(jk$theta_bc, bs$theta_bc))
cat("\n== Estimasi theta_ratio ==\n"); print(tabel_estimasi, digits = 6)

mse_study <- function(d, B_outer = 2000, B_inner = 200) {
  set.seed(2026)
  n <- nrow(d); truth <- stat_ratio(d)
  est <- t(replicate(B_outer, {
    ds <- d[sample(n, n, replace = TRUE), ]
    th <- stat_ratio(ds)
    idx <- matrix(sample(n, n * B_inner, replace = TRUE), B_inner, n)
    inner <- rowMeans(matrix(ds$y[idx], B_inner)) / rowMeans(matrix(ds$x[idx], B_inner))
    c(th, jackknife(ds, stat_ratio)$theta_bc, 2 * th - mean(inner))
  }))
  colnames(est) <- c("Plug-in", "Koreksi Jackknife", "Koreksi Bootstrap")
  data.frame(Estimator = colnames(est),
             Bias2 = (colMeans(est) - truth)^2,
             Variansi = apply(est, 2, var),
             MSE = colMeans((est - truth)^2), row.names = NULL)
}
tabel_mse <- mse_study(data)
cat("\n== Perbandingan MSE ==\n"); print(tabel_mse, digits = 6)


### D. TANTANGAN 3: INFLUENCE FUNCTION 

# Empirical influence (jackknife): EIF_i = (n-1) * (theta_hat - theta_(i))
eif <- (n - 1) * (jk$theta_hat - jk$theta_i)
tabel_eif <- data.frame(i = 1:n, x = x, y = y, theta_i = jk$theta_i,
                        selisih = jk$theta_hat - jk$theta_i, EIF = eif)
cat("\n== Empirical Influence ==\n"); print(tabel_eif, digits = 5)
cat("Rasio |EIF_15| / rata-rata |EIF| lain :", abs(eif[15]) / mean(abs(eif[-15])), "\n")
cat("Rasio |EIF_15| / maksimum |EIF| lain  :", abs(eif[15]) / max(abs(eif[-15])), "\n")

plot_influence <- function() {
  plot(1:n, eif, type = "h", lwd = 3, xaxt = "n",
       col = ifelse(1:n == 15, "red", "navy"),
       xlab = "Observasi ke-i", ylab = "EIF",
       main = "Influence Index Plot: theta_ratio")
  axis(1, at = 1:n); abline(h = 0, lty = 2)
  points(1:n, eif, pch = 19, col = ifelse(1:n == 15, "red", "navy"))
}
plot_influence()

### TANTANGAN 4: 4 JENIS CI 95%

ci_all <- function(bs, jk, alpha = 0.05) {
  th <- bs$theta_hat; tb <- bs$theta_b
  q <- function(p) unname(quantile(tb, p))
  p <- c(alpha / 2, 1 - alpha / 2)
  
  normal <- (th - bs$bias) + qnorm(p) * bs$se
  basic  <- 2 * th - q(rev(p))
  perc   <- q(p)
  
  z0 <- qnorm(mean(tb < th))                    # koreksi bias
  d  <- jk$theta_dot - jk$theta_i
  a  <- sum(d^3) / (6 * sum(d^2)^1.5)           # akselerasi dari jackknife
  z  <- qnorm(p)
  adj <- pnorm(z0 + (z0 + z) / (1 - a * (z0 + z)))
  bca <- q(adj)
  
  tab <- data.frame(Metode = c("Normal", "Basic", "Percentile", "BCa"),
                    Bawah = c(normal[1], basic[1], perc[1], bca[1]),
                    Atas  = c(normal[2], basic[2], perc[2], bca[2]))
  tab$Lebar <- tab$Atas - tab$Bawah
  list(tabel = tab, z0 = z0, a = a, alpha_bca = adj)
}
ci <- ci_all(bs, jk)
cat("\n== Interval Kepercayaan 95% ==\n"); print(ci$tabel, digits = 6)
cat("z0 =", ci$z0, "| a =", ci$a, "| alpha1, alpha2 =", ci$alpha_bca, "\n")

plot_ci <- function() {
  hist(bs$theta_b, breaks = 40, col = "lightblue", border = "white",
       main = "Distribusi Bootstrap theta_ratio", xlab = "theta*",
       xlim = range(bs$theta_b, ci$tabel$Bawah, ci$tabel$Atas))
  abline(v = bs$theta_hat, col = "red", lwd = 2)
  warna <- c("black", "orange", "darkgreen", "purple")
  for (k in 1:4) abline(v = c(ci$tabel$Bawah[k], ci$tabel$Atas[k]),
                        col = warna[k], lty = 2, lwd = 2)
  legend("topright", c("theta_hat", ci$tabel$Metode),
         col = c("red", warna), lty = c(1, 2, 2, 2, 2), bty = "n", cex = 0.8)
}
plot_ci()

### TANTANGAN 5: KEGAGALAN JACKKNIFE PADA KUANTIL 

jk_q <- jackknife(data, stat_risk)
bs_q <- bootstrap(data, stat_risk, B)
cat("\n== theta_risk = Q0.90(X) ==\n")
cat("theta_hat    :", jk_q$theta_hat, "\n")
cat("Jackknife    : bias =", jk_q$bias, " SE =", jk_q$se, "\n")
cat("Bootstrap    : bias =", bs_q$bias, " SE =", bs_q$se, "\n")
cat("Nilai unik theta_(i)  :\n"); print(table(round(jk_q$theta_i, 4)))
cat("Jumlah nilai unik bootstrap:", length(unique(round(bs_q$theta_b, 8))), "\n")

plot_failure <- function() {
  op <- par(mfrow = c(1, 2))
  xl <- range(jk_q$theta_i, bs_q$theta_b)
  hist(jk_q$theta_i, breaks = seq(xl[1], xl[2], length.out = 40), col = "tomato",
       xlim = xl, main = "Jackknife (n = 15)", xlab = "theta_(i)")
  abline(v = jk_q$theta_hat, lwd = 2, lty = 2)
  hist(bs_q$theta_b, breaks = seq(xl[1], xl[2], length.out = 40), col = "skyblue",
       xlim = xl, main = "Bootstrap (B = 2000)", xlab = "theta*")
  abline(v = bs_q$theta_hat, lwd = 2, lty = 2)
  par(op)
}
plot_failure()

# Bukti Monte Carlo: rasio SE_jack / SE_sebenarnya saat n membesar.
# Populasi lognormal dipilih sebagai contoh data positif dan menceng.
sim_consistency <- function(ns = c(15, 50, 200, 1000), R = 1000) {
  set.seed(2026)
  gen <- function(m) data.frame(x = rlnorm(m, log(13.5), 0.22))
  do.call(rbind, lapply(ns, function(m) {
    se_true <- sd(replicate(20000, stat_risk(gen(m))))
    res <- t(replicate(R, {
      d <- gen(m)
      s <- sample(d$x, m * 500, replace = TRUE)
      qb <- apply(matrix(s, 500), 1, quantile, probs = 0.9, names = FALSE)
      c(jackknife(d, stat_risk)$se, sd(qb))
    })) / se_true
    data.frame(n = m, Mean_JK = mean(res[, 1]), SD_JK = sd(res[, 1]),
               Mean_Boot = mean(res[, 2]), SD_Boot = sd(res[, 2]))
  }))
}
tabel_sim <- sim_consistency()
cat("\n== Rasio SE taksiran / SE sebenarnya (ideal = 1) ==\n"); print(tabel_sim, digits = 4)