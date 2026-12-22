# ===================================================================
# INTERAKTIVNÍ SHINY APLIKACE: PŘÍBUZNOST A PLEMENNÁ HODNOTA (QG 4) - verze 1.4
# (Matice příbuznosti A a její inverze, BLUP a Hendersonovy rovnice,
#  genomická příbuznost G a GBLUP, genomická selekce)
# Vychází z textu "Příbuznost a odhad plemenných hodnot" (T. Urban, MENDELU)
# Závislosti: pouze shiny a ggplot2 (shinythemes volitelně)
# ===================================================================

if (!requireNamespace("shiny", quietly = TRUE)) install.packages("shiny")
if (!requireNamespace("ggplot2", quietly = TRUE)) install.packages("ggplot2")

library(shiny)
library(ggplot2)

app_theme <- if (requireNamespace("shinythemes", quietly = TRUE)) {
  shinythemes::shinytheme("united")
} else {
  NULL
}

app_version <- "1.4"

# Barvy (Okabe-Ito, rozlišitelné i při poruchách barevného vidění)
COL <- c(A = "#0072B2", D = "#D55E00", G = "#56B4E9", E = "#009E73",
         I = "#CC79A7", P = "#444444", GE = "#E69F00")

# -------------------------------------------------------------------
# LOGO (jako v QG_5; soubor www/logo.png je volitelný)
# -------------------------------------------------------------------
logo_soubor <- "logo.png"
logo_odkaz  <- "https://umfgz.af.mendelu.cz"
logo_text   <- "MENDELU"
logo_vyska  <- 36

vytvor_logo_html <- function() {
  obsah <- if (file.exists(file.path("www", logo_soubor))) {
    tags$img(src = logo_soubor, alt = logo_text, style = paste0("height: ", logo_vyska, "px;"))
  } else {
    logo_text
  }
  as.character(tags$a(href = logo_odkaz, target = "_blank", rel = "noopener noreferrer",
                      class = "navbar-logo", title = logo_text, obsah))
}

js_string <- function(x) {
  # bezpečné vložení řetězce do JavaScriptu bez závislosti na jsonlite
  x <- gsub("\\\\", "\\\\\\\\", x)
  x <- gsub("\"", "\\\\\"", x)
  x <- gsub("\n", " ", x)
  paste0("\"", x, "\"")
}

logo_js <- paste0(
  "var logoHtml = ", js_string(vytvor_logo_html()), ";\n",
  "$(function() { $('.navbar > .container-fluid').first().append(logoHtml); });"
)

app_css <- "
.navbar-logo { position: absolute; right: 15px; top: 0; height: 56px; display: flex;
  align-items: center; z-index: 1100; color: #fff; font-weight: bold; text-decoration: none; }
.navbar-logo:hover, .navbar-logo:focus { opacity: 0.85; color: #fff; text-decoration: none; }
@media (max-width: 767px) { .navbar-logo { right: 60px; } }
.formula-box { background-color: #f8f9fa; border: 1px solid #0072B2; border-radius: 6px;
  padding: 10px 14px; margin: 10px 0; font-family: 'Segoe UI', Arial, sans-serif; line-height: 1.7; }
.vbox { display: inline-block; min-width: 118px; margin: 4px 6px 4px 0; padding: 6px 12px;
  border-left: 4px solid #0072B2; background: #f8f9fa; border-radius: 4px; vertical-align: top; }
.vbox .lab { font-size: 0.8em; color: #555; }
.vbox .val { font-size: 1.25em; font-weight: bold; }
.note-box { background: #fff8e1; border-left: 4px solid #E69F00; padding: 8px 12px;
  margin: 10px 0; border-radius: 4px; }
.ok-box { background: #e8f5e9; border-left: 4px solid #2e7d32; padding: 8px 12px;
  margin: 10px 0; border-radius: 4px; }
.r-code-box { background-color: #272822; color: #f8f8f2; border-radius: 6px; padding: 12px;
  font-family: 'Consolas', 'Courier New', monospace; font-size: 0.88em; overflow-x: auto; white-space: pre; }
.table { font-size: 0.95em; }
details.r-details { margin: 12px 0; }
details.r-details summary { cursor: pointer; font-weight: 600; color: #0072B2; padding: 6px 0; user-select: none; }
details.r-details summary:hover { text-decoration: underline; }
"

# -------------------------------------------------------------------
# POMOCNÉ FUNKCE (formátování)
# -------------------------------------------------------------------
fmt <- function(x, d = 2) {
  unname(ifelse(is.na(x), "NA", formatC(round(x, d) + 0, format = "f", digits = d, decimal.mark = ",")))
}
fmt_p <- function(p) unname(ifelse(is.na(p), "NA", ifelse(p < 0.001, "< 0,001", fmt(p, 3))))
vbox <- function(label, value, col = "#0072B2") {
  div(class = "vbox", style = paste0("border-left-color:", col, ";"),
      div(class = "lab", HTML(label)), div(class = "val", value))
}
Vs <- function(s) paste0("<i>V</i><sub>", s, "</sub>")   # V s dolním indexem
r_code_details <- function(txt, label = "Zobrazit R kód výpočtu") {
  tags$details(
    class = "r-details",
    tags$summary(label),
    tags$pre(class = "r-code-box", txt)
  )
}
vec_r <- function(x) paste0("c(", paste(ifelse(is.na(x), "NA", x), collapse = ", "), ")")

# -------------------------------------------------------------------
# JÁDRO: PŘÍBUZNOST, BLUP, GENOMICKÁ PŘÍBUZNOST
# -------------------------------------------------------------------

# --- Rodokmen: načtení z textu (řádky "zvíře otec matka"; NA, 0 nebo . = neznámý) ---
parse_pedigree <- function(txt) {
  lines <- trimws(unlist(strsplit(txt, "\n")))
  lines <- lines[nzchar(lines) & !grepl("^#", lines)]
  if (length(lines) == 0) return(list(error = "Rodokmen je prázdný."))
  parts <- strsplit(lines, "[[:space:],;]+")
  if (any(lengths(parts) != 3))
    return(list(error = "Každý řádek musí mít tři hodnoty: zvíře, otec, matka (neznámý rodič = NA)."))
  m <- do.call(rbind, parts)
  num <- function(x) { x[x %in% c("NA", "0", ".", "-", "")] <- NA; suppressWarnings(as.integer(x)) }
  id <- suppressWarnings(as.integer(m[, 1])); s <- num(m[, 2]); d <- num(m[, 3])
  if (anyNA(id)) return(list(error = "Čísla zvířat (první sloupec) musí být celá čísla."))
  if (!identical(id, seq_along(id)))
    return(list(error = "Zvířata musí být očíslována postupně 1, 2, 3, ... (rodiče musí mít menší číslo než potomci)."))
  n <- length(id)
  if (any(!is.na(s) & (s >= id | s < 1)) || any(!is.na(d) & (d >= id | d < 1)))
    return(list(error = "Rodiče musí mít menší číslo než potomek a musí existovat."))
  if (any(!is.na(s) & !is.na(d) & s == d))
    return(list(error = "Otec a matka téhož zvířete nesmí být totéž zvíře."))
  list(sire = s, dam = d, n = n)
}

# --- Záznamy: řádky "zvíře skupina(stádo) hodnota" ---
parse_records <- function(txt, n) {
  lines <- trimws(unlist(strsplit(txt, "\n")))
  lines <- lines[nzchar(lines) & !grepl("^#", lines)]
  if (length(lines) == 0) return(list(error = "Nejsou zadány žádné záznamy."))
  parts <- strsplit(lines, "[[:space:];]+")
  if (any(lengths(parts) != 3))
    return(list(error = "Každý záznam musí mít tři hodnoty: zvíře, stádo, užitkovost."))
  m <- do.call(rbind, parts)
  an <- suppressWarnings(as.integer(m[, 1])); y <- suppressWarnings(as.numeric(sub(",", ".", m[, 3])))
  if (anyNA(an) || anyNA(y)) return(list(error = "Číslo zvířete a užitkovost musí být čísla."))
  if (any(an < 1 | an > n)) return(list(error = "Záznam odkazuje na zvíře, které není v rodokmenu."))
  list(animal = an, herd = m[, 2], y = y)
}

# --- Tabulková metoda (vektorizovaná) ---
tabularni_A <- function(sire, dam) {
  n <- length(sire)
  A <- matrix(0, n, n)
  for (i in seq_len(n)) {
    s <- sire[i]; d <- dam[i]
    if (i > 1) {
      radek <- numeric(i - 1)
      if (!is.na(s)) radek <- radek + A[s, 1:(i - 1)]
      if (!is.na(d)) radek <- radek + A[d, 1:(i - 1)]
      A[i, 1:(i - 1)] <- 0.5 * radek
      A[1:(i - 1), i] <- A[i, 1:(i - 1)]
    }
    A[i, i] <- 1 + if (!is.na(s) && !is.na(d)) 0.5 * A[s, d] else 0
  }
  A
}

# --- Hendersonova pravidla pro A^-1; vrací i tabulku d_ii ---
henderson_Ainv <- function(sire, dam, A = NULL, details = FALSE) {
  n <- length(sire)
  if (is.null(A)) A <- tabularni_A(sire, dam)
  Fi <- diag(A) - 1
  Ai <- matrix(0, n, n)
  tab <- data.frame(zvire = seq_len(n), otec = sire, matka = dam, Fs = NA_real_, Fd = NA_real_, dii = NA_real_)
  for (i in seq_len(n)) {
    s <- sire[i]; d <- dam[i]
    Fs <- if (is.na(s)) 0 else Fi[s]
    Fd <- if (is.na(d)) 0 else Fi[d]
    dii <- if (!is.na(s) && !is.na(d)) 0.5 - 0.25 * (Fs + Fd)
           else if (!is.na(s) || !is.na(d)) 0.75 - 0.25 * (Fs + Fd)
           else 1
    alpha <- 1 / dii
    tab$Fs[i] <- if (is.na(s)) NA else Fs; tab$Fd[i] <- if (is.na(d)) NA else Fd; tab$dii[i] <- dii
    Ai[i, i] <- Ai[i, i] + alpha
    for (p in c(s, d)) if (!is.na(p)) {
      Ai[p, p] <- Ai[p, p] + alpha / 4
      Ai[i, p] <- Ai[i, p] - alpha / 2
      Ai[p, i] <- Ai[p, i] - alpha / 2
    }
    if (!is.na(s) && !is.na(d)) {
      Ai[s, d] <- Ai[s, d] + alpha / 4
      Ai[d, s] <- Ai[d, s] + alpha / 4
    }
  }
  if (details) list(Ainv = Ai, tab = tab) else Ai
}

# --- Hendersonovy smíšené rovnice (animal model) ---
# K^-1 = Kinv (A^-1 nebo G^-1), diagK = diagonála K (pro spolehlivost)
mme_solve <- function(X, Z, y, Kinv, diagK, lambda) {
  nb <- ncol(X)
  LS <- rbind(cbind(crossprod(X), crossprod(X, Z)),
              cbind(crossprod(Z, X), crossprod(Z) + Kinv * lambda))
  PS <- rbind(crossprod(X, y), crossprod(Z, y))
  C <- solve(LS)
  sol <- C %*% PS
  idx <- seq_len(nb)
  m <- diag(C)[-idx]
  list(b = as.vector(sol[idx]), u = as.vector(sol[-idx]),
       r2 = 1 - m * lambda / diagK, pev_rel = m * lambda)
}

blup_animal <- function(sire, dam, rec, h2) {
  n <- length(sire)
  A <- tabularni_A(sire, dam)
  Ainv <- henderson_Ainv(sire, dam, A)
  herd <- factor(rec$herd, levels = unique(rec$herd))
  X <- sapply(levels(herd), function(l) as.numeric(herd == l))
  X <- matrix(X, nrow = length(herd), dimnames = list(NULL, levels(herd)))
  Z <- matrix(0, length(rec$y), n); Z[cbind(seq_along(rec$y), rec$animal)] <- 1
  lambda <- (1 - h2) / h2
  fit <- mme_solve(X, Z, matrix(rec$y, ncol = 1), Ainv, diag(A), lambda)
  fit$herds <- levels(herd); fit$A <- A; fit$lambda <- lambda
  fit$nrec <- as.vector(table(factor(rec$animal, levels = seq_len(n))))
  fit
}

# --- Simulace rodokmenu a plemenných hodnot (kap. 2.7) ---
sim_pedigree <- function(n_gen, per) {
  n <- n_gen * per
  sire <- rep(NA_integer_, n); dam <- rep(NA_integer_, n)
  for (g in 2:n_gen) {
    predchozi <- ((g - 2) * per + 1):((g - 1) * per)
    for (i in ((g - 1) * per + 1):(g * per)) {
      rodice <- sample(predchozi, 2)
      sire[i] <- rodice[1]; dam[i] <- rodice[2]
    }
  }
  list(sire = sire, dam = dam, n = n)
}

sim_blup_experiment <- function(n_gen, per, h2, herd_diff) {
  ped <- sim_pedigree(n_gen, per); n <- ped$n
  VA <- 1; Ve <- (1 - h2) / h2 * VA; lambda <- Ve / VA
  A <- tabularni_A(ped$sire, ped$dam); Fi <- diag(A) - 1
  tbv <- numeric(n)
  for (i in 1:n) {
    if (is.na(ped$sire[i])) tbv[i] <- rnorm(1, 0, sqrt(VA))
    else {
      dii <- 0.5 - 0.25 * (Fi[ped$sire[i]] + Fi[ped$dam[i]])
      tbv[i] <- 0.5 * (tbv[ped$sire[i]] + tbv[ped$dam[i]]) + rnorm(1, 0, sqrt(dii * VA))
    }
  }
  stado <- sample(1:2, n, replace = TRUE)
  y <- 10 + c(0, herd_diff)[stado] + tbv + rnorm(n, 0, sqrt(Ve))
  X <- cbind(as.numeric(stado == 1), as.numeric(stado == 2))
  Ainv <- henderson_Ainv(ped$sire, ped$dam, A)
  fit <- mme_solve(X, diag(n), matrix(y, ncol = 1), Ainv, diag(A), lambda)
  y_adj <- y - ave(y, stado)
  list(tbv = tbv, ebv = fit$u, r2 = fit$r2, y = y, y_adj = y_adj,
       cors = c(fenotyp = cor(y, tbv), fenotyp_stado = cor(y_adj, tbv), BLUP = cor(fit$u, tbv)),
       n = n)
}

# --- Přímé vzorce BLUE/BLUP vs MME (kap. 2.8; sire model) ---
sire_direct_vs_mme <- function(y, X, Z, Va, Ve) {
  nz <- ncol(Z)
  R <- diag(length(y)) * Ve; G <- diag(nz) * (Va / 4)
  V <- Z %*% G %*% t(Z) + R; Vi <- solve(V)
  b <- solve(t(X) %*% Vi %*% X) %*% (t(X) %*% Vi %*% y)
  u <- G %*% t(Z) %*% Vi %*% (y - X %*% b)
  Ri <- solve(R)
  LS <- rbind(cbind(t(X) %*% Ri %*% X, t(X) %*% Ri %*% Z),
              cbind(t(Z) %*% Ri %*% X, t(Z) %*% Ri %*% Z + solve(G)))
  PS <- rbind(t(X) %*% Ri %*% y, t(Z) %*% Ri %*% y)
  bu <- as.vector(solve(LS) %*% PS)
  list(direct = c(as.vector(b), as.vector(u)), mme = bu)
}

# zobecněná inverze přes SVD (bez balíčku MASS)
ginv_svd <- function(M, tol = 1e-8) {
  s <- svd(M); pos <- s$d > tol * max(s$d)
  s$v[, pos, drop = FALSE] %*% (t(s$u[, pos, drop = FALSE]) / s$d[pos])
}

# --- Genomická příbuznost (VanRaden, metoda 1) ---
genomicka_G <- function(M, p = colMeans(M) / 2) {
  Z <- sweep(M, 2, 2 * p)
  k <- 2 * sum(p * (1 - p))
  tcrossprod(Z) / k
}

# --- Sdružená matice příbuznosti H a H^-1 (Legarra et al., 2009; ssGBLUP) ---
matice_H <- function(A, G, geno_ids, w = 0.05) {
  n <- nrow(A)
  idx2 <- as.integer(geno_ids)
  idx1 <- setdiff(seq_len(n), idx2)
  A22 <- A[idx2, idx2, drop = FALSE]
  Gw <- (1 - w) * G + w * A22
  A22i <- solve(A22)
  Gwi <- solve(Gw)
  Ainv <- solve(A)
  Hinv <- Ainv
  Hinv[idx2, idx2] <- Hinv[idx2, idx2] + (Gwi - A22i)

  H <- A
  if (length(idx1) > 0) {
    A12 <- A[idx1, idx2, drop = FALSE]
    A21 <- A[idx2, idx1, drop = FALSE]
    W <- A12 %*% A22i
    H[idx1, idx1] <- A[idx1, idx1, drop = FALSE] + W %*% (Gw - A22) %*% t(W)
    H[idx1, idx2] <- W %*% Gw
    H[idx2, idx1] <- t(H[idx1, idx2])
  }
  H[idx2, idx2] <- Gw
  list(H = H, Hinv = Hinv, Gw = Gw, Ainv = Ainv, A22 = A22, idx1 = idx1, idx2 = idx2)
}

parse_matrix <- function(txt) {
  lines <- trimws(unlist(strsplit(txt, "\n")))
  lines <- lines[nzchar(lines) & !grepl("^#", lines)]
  if (length(lines) < 2) return(list(error = "Zadejte alespoň dvě zvířata (dva řádky)."))
  parts <- strsplit(lines, "[[:space:],;]+")
  if (length(unique(lengths(parts))) != 1) return(list(error = "Všechny řádky musí mít stejný počet SNP."))
  M <- suppressWarnings(matrix(as.numeric(unlist(parts)), nrow = length(parts), byrow = TRUE))
  if (anyNA(M) || any(!(M %in% c(0, 1, 2)))) return(list(error = "Genotypy musí být kódovány 0, 1 nebo 2."))
  if (ncol(M) < 2) return(list(error = "Zadejte alespoň dva SNP."))
  dimnames(M) <- list(paste0("zvire", seq_len(nrow(M))), paste0("SNP", seq_len(ncol(M))))
  list(M = M)
}

# --- Přenos genů: gameta s crossoverem ---
make_r <- function(n_chr, n_snp_chr, morgan) {
  m <- n_chr * n_snp_chr
  r <- rep(morgan / n_snp_chr, m)
  r[seq(1, m, by = n_snp_chr)] <- 0.5
  r
}
gameta <- function(h1, h2, r) {
  prepnuti <- runif(length(r)) < r
  vyber <- (cumsum(prepnuti) + sample(0:1, 1)) %% 2
  ifelse(vyber == 0, h1, h2)
}

sim_fullsibs <- function(n_sib, n_chr, n_snp_chr, morgan) {
  m <- n_chr * n_snp_chr; r <- make_r(n_chr, n_snp_chr, morgan)
  hap <- function() rbinom(m, 1, 0.5)
  otec <- list(hap(), hap()); matka <- list(hap(), hap())
  M <- t(replicate(n_sib, gameta(otec[[1]], otec[[2]], r) + gameta(matka[[1]], matka[[2]], r)))
  G <- genomicka_G(M, p = rep(0.5, m))
  G[upper.tri(G)]
}

# --- Simulace GBLUP vs BLUP (kap. 3.6) ---
sim_gblup_experiment <- function(n_gen, per, n_chr, n_snp_chr, morgan, h2) {
  m <- n_chr * n_snp_chr; r <- make_r(n_chr, n_snp_chr, morgan)
  n <- n_gen * per
  VA <- 1; Ve <- (1 - h2) / h2; lambda <- Ve / VA
  H1 <- H2 <- matrix(0, n, m)
  H1[1:per, ] <- rbinom(per * m, 1, 0.5); H2[1:per, ] <- rbinom(per * m, 1, 0.5)
  sire <- dam <- rep(NA_integer_, n)
  for (i in (per + 1):n) {
    g <- (i - 1) %/% per + 1
    predchozi <- ((g - 2) * per + 1):((g - 1) * per)
    rod <- sample(predchozi, 2)
    sire[i] <- rod[1]; dam[i] <- rod[2]
    H1[i, ] <- gameta(H1[rod[1], ], H2[rod[1], ], r)
    H2[i, ] <- gameta(H1[rod[2], ], H2[rod[2], ], r)
  }
  M <- H1 + H2
  p <- colMeans(M) / 2
  Zc <- sweep(M, 2, 2 * p); k <- 2 * sum(p * (1 - p))
  tbv <- as.vector(Zc %*% rnorm(m, 0, sqrt(VA / k)))
  stado <- sample(1:2, n, replace = TRUE)
  y <- 10 + c(0, 2)[stado] + tbv + rnorm(n, 0, sqrt(Ve))
  A <- tabularni_A(sire, dam); G <- genomicka_G(M, p)
  trening <- 1:((n_gen - 1) * per); kand <- ((n_gen - 1) * per + 1):n
  X <- cbind(as.numeric(stado == 1), as.numeric(stado == 2))
  Xt <- X[trening, , drop = FALSE]
  Zt <- diag(n)[trening, , drop = FALSE]
  yt <- matrix(y[trening], ncol = 1)
  one <- function(K) {
    tryCatch(
      mme_solve(Xt, Zt, yt, solve(K), diag(K), lambda),
      error = function(e) NULL
    )
  }
  fA <- one(A)
  fG <- one(G + diag(0.01, n))
  if (is.null(fA) || is.null(fG)) {
    return(list(error = "Numerická singularita při řešení rovnic (zkuste jiný seed, více SNP nebo větší populaci)."))
  }
  list(A = A, G = G, tbv = tbv, kand = kand,
       uA = fA$u, uG = fG$u, r2A = fA$r2, r2G = fG$r2,
       corA = cor(fA$u[kand], tbv[kand]), corG = cor(fG$u[kand], tbv[kand]),
       slopeG = unname(coef(lm(tbv[kand] ~ fG$u[kand]))[2]),
       slopeA = unname(coef(lm(tbv[kand] ~ fA$u[kand]))[2]),
       var_tbv = var(tbv), n = n)
}

# --- Přesnost genomické předpovědi (Daetwyler) a roční pokrok ---
acc_daetwyler <- function(N, h2, Me) sqrt(N * h2 / (N * h2 + Me))
dG_year <- function(i, r, sigmaA, L) i * r * sigmaA / L

# --- Analýza drah ---
path_a <- function(L, FA = 0) sum((0.5)^L * (1 + FA))

# -------------------------------------------------------------------
# UŽIVATELSKÉ ROZHRANÍ
# -------------------------------------------------------------------
help_seed <- "Stejné číslo dává stejné náhodné výsledky, jiné číslo dá jinou simulaci."

ped_help <- HTML(paste0("Jeden řádek na zvíře: <code>zvíře otec matka</code>. Neznámý rodič = <code>NA</code>. ",
                        "Zvířata číslujte 1, 2, 3, ... tak, aby rodiče měli menší číslo než potomci."))

ui <- navbarPage(
  theme = app_theme,
  title = "QG 4: Příbuznost a plemenná hodnota",
  header = tags$head(tags$style(HTML(app_css)), tags$script(HTML(logo_js))),
  footer = tags$div(
    class = "text-muted",
    style = "text-align: center; padding: 12px; margin-top: 20px; border-top: 1px solid #ddd; font-size: 0.9em;",
    HTML(paste0("Autor: <b>Tomáš Urban</b>, UMFGZ, AF MENDELU © ", format(Sys.Date(), "%Y"),
                " (verze ", app_version, ") | ")),
    actionLink("btn_cite_modal", "Jak citovat tuto aplikaci", icon = icon("quote-right"),
               style = "font-weight: bold; color: #2c7be5;")
  ),

  # =================================================================
  # 0. ÚVOD
  # =================================================================
  tabPanel(
    "Úvod",
    fluidRow(column(
      10, offset = 1,
      h3("Hodnocení genetické příbuznosti a odhad plemenné hodnoty"),
      p("Aplikace doprovází text ", tags$i("Příbuznost a odhad plemenných hodnot"),
        " a sleduje jeho tři části: jak z rodokmenu spočítat příbuznost (matice A), jak z fenotypů, stád a příbuzenských vztahů předpovědět ",
        "plemennou hodnotu (BLUP) a jak se výpočet změní, když příbuznost zjistíme z genotypů (matice G, GBLUP). ",
        "Všechny výpočty probíhají přímo v aplikaci a odpovídají ukázkám z textu."),
      div(class = "formula-box", HTML(paste0(
        "<b>Příbuznost:</b> ", "<i>a</i><sub>XY</sub> = 2θ<sub>XY</sub> = Σ (½)<sup>L</sup>(1 + <i>F</i><sub>A</sub>), &nbsp; <i>F</i><sub>X</sub> = ½<i>a</i><sub>SD</sub>, &nbsp; cov(<i>a</i><sub>X</sub>, <i>a</i><sub>Y</sub>) = <i>a</i><sub>XY</sub>σ²<sub>A</sub><br>",
        "<b>Model:</b> <b>y</b> = <b>Xb</b> + <b>Zu</b> + <b>e</b>, &nbsp; var(<b>u</b>) = <b>A</b>σ²<sub>A</sub><br>",
        "<b>Hendersonovy rovnice:</b> [<b>X'X</b>, <b>X'Z</b>; <b>Z'X</b>, <b>Z'Z</b> + λ<b>A</b><sup>−1</sup>] [<b>b̂</b>; <b>û</b>] = [<b>X'y</b>; <b>Z'y</b>], &nbsp; λ = (1 − <i>h</i>²)/<i>h</i>²<br>",
        "<b>Spolehlivost:</b> <i>r</i>² = 1 − PEV/σ²<sub>A</sub> = 1 − <i>C</i><sup>22</sup><sub>ii</sub>λ/<i>A</i><sub>ii</sub><br>",
        "<b>Genomická příbuznost:</b> <b>G</b> = <b>ZZ'</b>/<i>k</i>, &nbsp; <b>Z</b> = <b>M</b> − 2<i>p</i>, &nbsp; <i>k</i> = 2Σ<i>p</i><sub>j</sub>(1 − <i>p</i><sub>j</sub>); GBLUP = BLUP s <b>G</b><sup>−1</sup> místo <b>A</b><sup>−1</sup>"))),
      h4("Obsah záložek"),
      tags$ol(
        tags$li(tags$b("Příbuznost z rodokmenu:"), " matice A tabulkovou metodou, inbreeding, analýza drah a sestavení A⁻¹ Hendersonovými pravidly."),
        tags$li(tags$b("Odhad plemenné hodnoty (BLUP):"), " kalkulátor Hendersonových rovnic s vlastním rodokmenem a záznamy, stahování k průměru, ",
                "ověření na simulovaných datech a vztah mezi BLUE, BLUP a přímými vzorci."),
        tags$li(tags$b("Genomická příbuznost a odhad genomické PH (GBLUP):"), " matice G ze SNP, mendelovské štěpení u plných sourozenců, srovnání GBLUP a BLUP u kandidátů bez záznamu, ",
                "přesnost genomické předpovědi, genomická selekce a sdružená matice H (ssGBLUP)."),
        tags$li(tags$b("Přehled:"), " vzorce a typické hodnoty příbuznosti.")
      ),
      div(class = "note-box", HTML(paste0(
        "<b>Jak s aplikací pracovat:</b> v každé záložce je přednastavený příklad z textu (nabídka „Příklad“). Ověřte, že výsledky souhlasí s textem, ",
        "a teprve pak měňte rodokmen, záznamy nebo parametry. Do textových polí lze rodokmen i data psát nebo vkládat přímo.")))
    ))
  ),

  # =================================================================
  # 1. PŘÍBUZNOST Z RODOKMENU
  # =================================================================
  tabPanel(
    "1. Příbuznost z rodokmenu",
    tabsetPanel(
      id = "pb_tabs",
      tabPanel(
        "1A. Matice A a inbreeding",
        br(),
        sidebarLayout(
          sidebarPanel(
            width = 4,
            selectInput("pb_preset", "Příklad:",
                        choices = c("Rodokmen šesti zvířat (text, kap. 1)" = "ch1",
                                    "Plní sourozenci a jejich potomek" = "fs",
                                    "Polosourozenci: společný otec" = "hs",
                                    "Bratranci a jejich potomek" = "cous",
                                    "Vlastní rodokmen" = "own")),
            textAreaInput("pb_ped", "Rodokmen:", rows = 10,
                          value = "1 NA NA\n2 NA NA\n3 1 2\n4 1 NA\n5 4 3\n6 5 2"),
            helpText(ped_help),
            hr(),
            h5("Příbuznost dvojice"),
            numericInput("pb_i", "Zvíře i:", value = 5, min = 1, step = 1),
            numericInput("pb_j", "Zvíře j:", value = 3, min = 1, step = 1)
          ),
          mainPanel(
            width = 8,
            uiOutput("pb_err"),
            uiOutput("pb_pair"),
            plotOutput("pb_heat", height = "380px"),
            h4("Matice aditivní příbuznosti A"),
            tableOutput("pb_Atab"),
            h4(HTML("Inbreeding zvířat (<i>F</i> = <i>A</i><sub>ii</sub> − 1)")),
            tableOutput("pb_F"),
            uiOutput("pb_interp"),
            uiOutput("pb_code")
          )
        )
      ),
      tabPanel(
        "1B. Analýza drah",
        br(),
        sidebarLayout(
          sidebarPanel(
            width = 4,
            selectInput("pd_preset", "Příbuzenský vztah:",
                        choices = c("Rodič – potomek" = "po", "Plní sourozenci" = "fs", "Polosourozenci" = "hs",
                                    "Bratranci" = "cous", "Dvojití bratranci" = "dcous", "Vlastní nastavení" = "own")),
            h5("Skupiny cest"),
            fluidRow(column(6, numericInput("pd_n1", "Počet cest (1)", 1, min = 0, step = 1)),
                     column(6, numericInput("pd_L1", "Kroků L (1)", 2, min = 1, step = 1))),
            fluidRow(column(6, numericInput("pd_n2", "Počet cest (2)", 0, min = 0, step = 1)),
                     column(6, numericInput("pd_L2", "Kroků L (2)", 4, min = 1, step = 1))),
            numericInput("pd_FA", HTML("Inbreeding společného předka <i>F</i><sub>A</sub>:"), 0, min = 0, max = 1, step = 0.05),
            div(class = "formula-box", style = "font-size:0.9em;", HTML(
              "<i>a</i><sub>XY</sub> = Σ<sub>cesty</sub> (½)<sup>L</sup>(1 + <i>F</i><sub>A</sub>)<br>θ = <i>a</i><sub>XY</sub>/2, &nbsp; <i>F</i> potomka = ½<i>a</i><sub>XY</sub>"))
          ),
          mainPanel(
            width = 8,
            uiOutput("pd_boxes"),
            plotOutput("pd_plot", height = "280px"),
            h4("Typické hodnoty příbuznosti"),
            tableOutput("pd_ref"),
            uiOutput("pd_interp")
          )
        )
      ),
      tabPanel(
        "1C. Inverze A⁻¹ (Hendersonova pravidla)",
        br(),
        p("Používá rodokmen zadaný v záložce 1A."),
        uiOutput("ai_err"),
        uiOutput("ai_boxes"),
        fluidRow(
          column(6, plotOutput("ai_heat", height = "380px")),
          column(6, h4(HTML("Mendelovské štěpení <i>d</i><sub>ii</sub> a α<sub>i</sub>")), tableOutput("ai_tab"))
        ),
        h4("Matice A⁻¹ sestavená z rodokmenu"),
        tableOutput("ai_tab2"),
        uiOutput("ai_interp"),
        uiOutput("ai_code")
      )
    )
  ),

  # =================================================================
  # 2. BLUP
  # =================================================================
  tabPanel(
    "2. Odhad plemenné hodnoty (BLUP)",
    tabsetPanel(
      id = "bl_tabs",
      tabPanel(
        "2A. Kalkulátor Hendersonových rovnic",
        br(),
        sidebarLayout(
          sidebarPanel(
            width = 4,
            selectInput("bl_preset", "Příklad:",
                        choices = c("Př. 3: šest zvířat, záznamy jen u tří (animal model)" = "ex3",
                                    "Př. 1: nepříbuzná zvířata (stahování k průměru)" = "ex1",
                                    "Př. 2: matka a dcera (příbuznost mění předpovědi)" = "ex2",
                                    "Rodokmen z kap. 1 a dvě stáda" = "herds",
                                    "Vlastní data" = "own")),
            textAreaInput("bl_ped", "Rodokmen:", rows = 7,
                          value = "1 NA NA\n2 NA NA\n3 NA NA\n4 1 2\n5 3 2\n6 3 4"),
            textAreaInput("bl_rec", "Záznamy (zvíře stádo užitkovost):", rows = 5,
                          value = "4 1 200\n5 1 170\n6 1 180"),
            numericInput("bl_h2", HTML("Heritabilita <i>h</i>²:"), value = 0.3333333, min = 0.01, max = 0.99, step = 0.01),
            checkboxInput("bl_cmp", "Porovnat s modelem bez příbuznosti (A = I)", value = FALSE),
            helpText(ped_help)
          ),
          mainPanel(
            width = 8,
            uiOutput("bl_err"),
            uiOutput("bl_boxes"),
            fluidRow(
              column(7, tableOutput("bl_tab")),
              column(5, h5("BLUE pevných efektů (stáda)"), tableOutput("bl_herds"))
            ),
            plotOutput("bl_plot", height = "340px"),
            uiOutput("bl_interp"),
            uiOutput("bl_code")
          )
        )
      ),
      tabPanel(
        "2B. Stahování k průměru",
        br(),
        sidebarLayout(
          sidebarPanel(
            width = 4,
            textInput("sh_y", "Užitkovosti nepříbuzných zvířat:", value = "5000 6000 7000 8000 9000"),
            sliderInput("sh_h2", HTML("Heritabilita <i>h</i>²:"), min = 0.05, max = 0.95, value = 0.25, step = 0.05),
            div(class = "formula-box", style = "font-size:0.9em;", HTML(
              "Nepříbuzná zvířata s jedním záznamem: û<sub>i</sub> = <i>h</i>²(y<sub>i</sub> − μ̂)<br>λ = (1 − <i>h</i>²)/<i>h</i>²"))
          ),
          mainPanel(
            width = 8,
            uiOutput("sh_boxes"),
            plotOutput("sh_plot", height = "340px"),
            tableOutput("sh_tab"),
            uiOutput("sh_interp")
          )
        )
      ),
      tabPanel(
        "2C. Ověření na simulovaných datech",
        br(),
        sidebarLayout(
          sidebarPanel(
            width = 4,
            sliderInput("sm_gen", "Počet generací:", min = 3, max = 12, value = 8, step = 1),
            sliderInput("sm_per", "Zvířat v generaci:", min = 10, max = 50, value = 25, step = 5),
            sliderInput("sm_h2", HTML("Heritabilita <i>h</i>²:"), min = 0.05, max = 0.9, value = 0.25, step = 0.05),
            sliderInput("sm_hd", "Rozdíl mezi stády:", min = 0, max = 5, value = 2, step = 0.5),
            numericInput("sm_seed", "Počáteční hodnota generátoru (seed):", value = 2024, min = 1, step = 1),
            helpText(help_seed),
            actionButton("sm_go", "Nová simulace", class = "btn-primary", icon = icon("refresh")),
            actionButton("sm_rep", "Opakovat 50×", class = "btn-success", icon = icon("repeat"))
          ),
          mainPanel(
            width = 8,
            uiOutput("sm_boxes"),
            fluidRow(
              column(6, plotOutput("sm_scatter", height = "340px")),
              column(6, plotOutput("sm_rep_plot", height = "340px"))
            ),
            tableOutput("sm_table"),
            uiOutput("sm_interp")
          )
        )
      ),
      tabPanel(
        "2D. BLUE, odhadnutelnost a přímé vzorce",
        br(),
        sidebarLayout(
          sidebarPanel(
            width = 4,
            h5("Odhadnutelnost (čtyři dojnice ve dvou stádech)"),
            textInput("es_y", "Užitkovosti (stádo A, A, B, B):", value = "4000 5000 6000 7000"),
            hr(),
            h5("BLUE a BLUP: přímé vzorce vs. MME (sire model)"),
            textAreaInput("es_sire", "Potomek otec chov užitkovost:", rows = 7,
                          value = "1 1 1 790\n2 1 2 810\n3 2 1 730\n4 2 1 750\n5 3 1 820\n6 3 2 880"),
            numericInput("es_Va", HTML(paste0(Vs("A"), ":")), value = 8, min = 0.01, step = 1),
            numericInput("es_Ve", HTML(paste0(Vs("e"), ":")), value = 6, min = 0.01, step = 1)
          ),
          mainPanel(
            width = 8,
            h4("Pevné efekty: soustava normálních rovnic a singulární matice"),
            uiOutput("es_blue"),
            h4("Přímé vzorce a Hendersonovy rovnice pro otcovský/sire model"),
            uiOutput("es_err"),
            tableOutput("es_tab"),
            uiOutput("es_interp"),
            uiOutput("es_code")
          )
        )
      )
    )
  ),

  # =================================================================
  # 3. GENOMICKÁ PŘÍBUZNOST
  # =================================================================
  tabPanel(
    "3. Genomická příbuznost a odhad genomické PH (GBLUP)",
    tabsetPanel(
      id = "gn_tabs",
      tabPanel(
        "3A. Matice G (VanRaden)",
        br(),
        sidebarLayout(
          sidebarPanel(
            width = 4,
            textAreaInput("gm_M", "Genotypy M (řádek = zvíře, sloupec = SNP; 0, 1, 2):", rows = 6,
                          value = "1 1 2 1 0 2\n1 1 1 1 1 2\n0 0 1 0 2 1\n1 2 1 0 1 1"),
            checkboxInput("gm_pdata", "Frekvence alel spočítat z těchto dat", value = FALSE),
            textInput("gm_p", HTML("Frekvence alely B <i>p</i><sub>j</sub> (jedna na SNP):"), value = "0.5 0.4 0.6 0.3 0.5 0.7"),
            checkboxInput("gm_reg", "Regularizovat G + 0,01 I (pro inverzi)", value = FALSE)
          ),
          mainPanel(
            width = 8,
            uiOutput("gm_err"),
            uiOutput("gm_boxes"),
            plotOutput("gm_heat", height = "340px"),
            h4("Centrovaná matice Z = M − 2p"),
            tableOutput("gm_Z"),
            h4("Genomická matice příbuznosti G"),
            tableOutput("gm_G"),
            uiOutput("gm_interp"),
            uiOutput("gm_code")
          )
        )
      ),
      tabPanel(
        "3B. Mendelovské štěpení u plných sourozenců",
        br(),
        sidebarLayout(
          sidebarPanel(
            width = 4,
            sliderInput("ms_n", "Počet plných sourozenců:", min = 10, max = 100, value = 60, step = 5),
            sliderInput("ms_chr", "Chromozomů:", min = 2, max = 10, value = 10, step = 1),
            sliderInput("ms_snp", "SNP na chromozom:", min = 50, max = 300, value = 200, step = 50),
            sliderInput("ms_morgan", "Délka chromozomu (Morgan):", min = 0.3, max = 2, value = 0.9, step = 0.1),
            numericInput("ms_seed", "Počáteční hodnota generátoru (seed):", value = 11, min = 1, step = 1),
            helpText(help_seed),
            actionButton("ms_go", "Nová simulace", class = "btn-primary", icon = icon("refresh"))
          ),
          mainPanel(
            width = 8,
            uiOutput("ms_boxes"),
            plotOutput("ms_hist", height = "340px"),
            uiOutput("ms_interp")
          )
        )
      ),
      tabPanel(
        "3C. GBLUP versus BLUP",
        br(),
        sidebarLayout(
          sidebarPanel(
            width = 4,
            sliderInput("gb_gen", "Počet generací (poslední = kandidáti):", min = 4, max = 10, value = 6, step = 1),
            sliderInput("gb_per", "Zvířat v generaci:", min = 30, max = 100, value = 60, step = 10),
            sliderInput("gb_chr", "Chromozomů:", min = 2, max = 10, value = 5, step = 1),
            sliderInput("gb_snp", "SNP na chromozom:", min = 50, max = 200, value = 100, step = 50),
            sliderInput("gb_h2", HTML("Heritabilita <i>h</i>²:"), min = 0.1, max = 0.9, value = 0.25, step = 0.05),
            numericInput("gb_seed", "Počáteční hodnota generátoru (seed):", value = 2024, min = 1, step = 1),
            helpText(help_seed),
            actionButton("gb_go", "Spustit simulaci", class = "btn-primary", icon = icon("flask")),
            actionButton("gb_rep", "Opakovat 10×", class = "btn-success", icon = icon("repeat")),
            helpText("Trénovací populace jsou všechny generace kromě poslední; kandidáti poslední generace nemají fenotyp. ",
                     "Větší nastavení trvá déle (desítky sekund).")
          ),
          mainPanel(
            width = 8,
            uiOutput("gb_err"),
            uiOutput("gb_boxes"),
            fluidRow(
              column(6, plotOutput("gb_scatter", height = "340px")),
              column(6, plotOutput("gb_AG", height = "340px"))
            ),
            tableOutput("gb_table"),
            plotOutput("gb_rep_plot", height = "280px"),
            uiOutput("gb_interp")
          )
        )
      ),
      tabPanel(
        "3D. Přesnost a genomická selekce",
        br(),
        sidebarLayout(
          sidebarPanel(
            width = 4,
            sliderInput("ac_N", "Velikost referenční populace N:", min = 100, max = 20000, value = 5000, step = 100),
            sliderInput("ac_h2", HTML("Heritabilita <i>h</i>²:"), min = 0.05, max = 0.95, value = 0.3, step = 0.05),
            sliderInput("ac_Me", HTML("Efektivní počet segmentů genomu <i>M</i><sub>e</sub>:"), min = 50, max = 5000, value = 500, step = 50),
            hr(),
            h5("Roční genetický pokrok"),
            numericInput("ac_i", "Intenzita selekce i:", value = 1, min = 0.1, step = 0.1),
            numericInput("ac_sA", HTML("σ<sub>A</sub>:"), value = 1, min = 0.1, step = 0.1),
            fluidRow(column(6, numericInput("ac_r1", "Přesnost r (rodokmen)", 0.40, min = 0.05, max = 1, step = 0.05)),
                     column(6, numericInput("ac_L1", "L rodokmen (roky)", 5, min = 0.5, step = 0.5))),
            fluidRow(column(6, numericInput("ac_r2", "Přesnost r (genomika)", 0.70, min = 0.05, max = 1, step = 0.05)),
                     column(6, numericInput("ac_L2", "L genomika (roky)", 2.5, min = 0.5, step = 0.5)))
          ),
          mainPanel(
            width = 8,
            uiOutput("ac_boxes"),
            plotOutput("ac_plot", height = "340px"),
            uiOutput("ac_dg"),
            uiOutput("ac_interp")
          )
        )
      ),
      tabPanel(
        "3E. Sdružená matice H (ssGBLUP)",
        br(),
        sidebarLayout(
          sidebarPanel(
            width = 4,
            textAreaInput("ss_ped", "Rodokmen (všechna zvířata):", rows = 7,
                          value = "1 NA NA\n2 NA NA\n3 NA NA\n4 1 2\n5 3 2\n6 3 4"),
            textInput("ss_geno_ids", "Genotypovaná zvířata (blok 2, oddělená mezerou):", value = "4 5 6"),
            textAreaInput("ss_M", "Genotypy M pro blok 2 (řádek = zvíře v pořadí výše):", rows = 4,
                          value = "1 2 0 1 2 1\n0 1 1 2 1 0\n1 2 1 2 2 1"),
            sliderInput("ss_w", HTML("Váha rodokmenu <i>w</i> při regularizaci <b>G</b><sub>w</sub> = (1−<i>w</i>)<b>G</b> + <i>w</i><b>A</b><sub>22</sub>:"),
                        min = 0.01, max = 0.50, value = 0.05, step = 0.01),
            hr(),
            textAreaInput("ss_rec", "Záznamy (zvíře stádo užitkovost):", rows = 4,
                          value = "4 1 200\n5 1 170\n6 1 180"),
            numericInput("ss_h2", HTML("Heritabilita <i>h</i>²:"), value = 0.3333333, min = 0.01, max = 0.99, step = 0.01),
            helpText("Zvířata neuvedená v bloku 2 jsou negenotypovaná (blok 1). Genomická informace se na ně přenese přes rodokmen.")
          ),
          mainPanel(
            width = 8,
            uiOutput("ss_err"),
            uiOutput("ss_boxes"),
            fluidRow(
              column(6, plotOutput("ss_heat_H", height = "330px")),
              column(6, plotOutput("ss_heat_diff", height = "330px"))
            ),
            fluidRow(
              column(6, plotOutput("ss_heat_invdiff", height = "330px")),
              column(6, h4("Srovnání BLUP (A) a ssGBLUP (H)"), tableOutput("ss_tab"))
            ),
            h4("Sdružená matice příbuznosti H"),
            tableOutput("ss_Htab"),
            uiOutput("ss_interp"),
            uiOutput("ss_code")
          )
        )
      )
    )
  ),

  # =================================================================
  # 4. PŘEHLED
  # =================================================================
  tabPanel(
    "4. Přehled",
    fluidRow(column(
      10, offset = 1,
      h3("Souhrn vzorců"),
      tableOutput("ref_table"),
      h3("Matice A a G"),
      tableOutput("ref_AG"),
      h3("Nejčastější omyly"),
      tags$ul(
        tags$li("Matice A udává očekávanou příbuznost; u plných sourozenců je vždy 0,5, skutečný podíl sdílených alel kolísá. Právě to zachytí matice G."),
        tags$li(HTML("Inbreeding zvířete je roven příbuznosti jeho rodičů (<i>F</i> = ½ <i>a</i><sub>SD</sub>); diagonála matice A je 1 + <i>F</i>, nikoli <i>F</i>.")),
        tags$li("Rodiče musí mít v rodokmenu menší číslo než potomci; nesprávné řazení vede k chybným hodnotám."),
        tags$li("Nestrannost BLUP neznamená, že předpověď trefí skutečnou plemennou hodnotu: předpovědi jsou záměrně staženy k průměru."),
        tags$li("Plemenná hodnota se předpovídá, pevné efekty (stádo, rok) se odhadují. Matice X'X s úsekem i všemi stády je singulární."),
        tags$li("Spolehlivost se uvádí vždy spolu s plemennou hodnotou; zvíře s vysokou předpovědí a nízkou spolehlivostí je riskantní."),
        tags$li("Hodnoty G jsou vztaženy k populaci, z níž byly spočteny frekvence alel; mohou být záporné a diagonála může být menší než 1."),
        tags$li("Genomická předpověď slábne, když se kandidáti vzdalují od referenční populace; referenční populaci je nutné doplňovat.")
      ),
      p("Variance (a tedy h² a λ) se v ukázkách zadávají. V praxi se odhadují metodou REML a výsledné řešení se nazývá EBLUP."),
      h3("Klíčová metodická literatura"),
      tags$ul(
        tags$li(HTML("<b>Henderson, C. R. (1976).</b> A simple method for computing the inverse of a numerator relationship matrix used in prediction of breeding values. <i>Biometrics</i>, 32(1), 69–83.")),
        tags$li(HTML("<b>VanRaden, P. M. (2008).</b> Efficient methods to compute genomic predictions. <i>Journal of Dairy Science</i>, 91(11), 4414–4423.")),
        tags$li(HTML("<b>Daetwyler, H. D., Villanueva, B., &amp; Woolliams, J. A. (2008).</b> Accuracy of predicting the genetic risk of disease using a genome-wide approach. <i>PLoS ONE</i>, 3(10), e3395.")),
        tags$li(HTML("<b>Legarra, A., Aguilar, I., &amp; Misztal, I. (2009).</b> A relationship matrix including full pedigree and genomic information. <i>Journal of Dairy Science</i>, 92(9), 4656–4663."))
      )
    ))
  )
)

# -------------------------------------------------------------------
# SERVEROVÁ LOGIKA
# -------------------------------------------------------------------
nz <- function(x, default = 0) ifelse(is.null(x) || is.na(x), default, x)

fmt_mat <- function(M, d = 3) {
  out <- matrix(fmt(as.vector(M), d), nrow(M), ncol(M))
  dimnames(out) <- list(rownames(M), colnames(M)); out
}

heat_plot <- function(M, title, digits = 2, diverging = FALSE, lab_max = 14) {
  n <- nrow(M); m <- ncol(M)
  df <- expand.grid(i = seq_len(n), j = seq_len(m))
  df$v <- M[cbind(df$i, df$j)]
  p <- ggplot(df, aes(j, i, fill = v)) +
    geom_tile(colour = "white") +
    scale_y_reverse(breaks = seq_len(n)) +
    scale_x_continuous(breaks = seq_len(m), position = "top") +
    labs(title = title, x = NULL, y = NULL, fill = NULL) +
    theme_minimal(base_size = 12) + theme(panel.grid = element_blank())
  p <- if (diverging) {
    lim <- max(abs(df$v), 1e-9)
    p + scale_fill_gradient2(low = COL[["D"]], mid = "white", high = COL[["A"]], midpoint = 0, limits = c(-lim, lim))
  } else p + scale_fill_gradient(low = "white", high = COL[["A"]])
  if (max(n, m) <= lab_max) p <- p + geom_text(aes(label = fmt(v, digits)), size = if (max(n, m) > 8) 3 else 3.8)
  p
}

html_table <- function(df) {
  hdr <- tags$tr(lapply(names(df), function(h) tags$th(HTML(h))))
  rows <- lapply(seq_len(nrow(df)), function(i) tags$tr(lapply(df[i, ], function(x) tags$td(HTML(as.character(x))))))
  tags$table(class = "table table-bordered table-striped", style = "width:auto;", tags$thead(hdr), tags$tbody(rows))
}

server <- function(input, output, session) {

  base_theme <- theme_minimal(base_size = 13) + theme(legend.position = "bottom")

  observeEvent(input$btn_cite_modal, {
    showModal(modalDialog(
      title = "Jak citovat tuto aplikaci", size = "m", easyClose = TRUE, footer = modalButton("Zavřít"),
      p("Pokud aplikaci využijete ve své práci nebo výuce, citujte ji prosím následovně:"),
      tags$b("APA 7:"),
      div(style = "background: #f4f6f8; border-left: 3px solid #28a745; padding: 8px 12px; margin: 5px 0 10px 0; font-family: monospace; font-size: 0.9em;",
          paste0("Urban, T. (", format(Sys.Date(), "%Y"),
                 "). QG 4: Příbuznost a plemenná hodnota [Interaktivní webová aplikace]. ",
                 "Mendelova univerzita v Brně. [https://tgu-gen.github.io/QG4]"))
    ))
  })

  err_box <- function(msg) div(class = "note-box", style = "border-left-color:#D55E00; background:#fdecea;", HTML(paste0("<b>Chyba v zadání:</b> ", msg)))

  # =================================================================
  # 1A. MATICE A A INBREEDING
  # =================================================================
  observeEvent(input$pb_preset, {
    pr <- switch(input$pb_preset,
      ch1 = list("1 NA NA\n2 NA NA\n3 1 2\n4 1 NA\n5 4 3\n6 5 2", 5, 3),
      fs = list("1 NA NA\n2 NA NA\n3 1 2\n4 1 2\n5 3 4", 3, 4),
      hs = list("1 NA NA\n2 NA NA\n3 NA NA\n4 1 2\n5 1 3\n6 4 5", 4, 5),
      cous = list("1 NA NA\n2 NA NA\n3 1 2\n4 1 2\n5 NA NA\n6 NA NA\n7 3 5\n8 4 6\n9 7 8", 7, 8), NULL)
    if (!is.null(pr)) {
      updateTextAreaInput(session, "pb_ped", value = pr[[1]])
      updateNumericInput(session, "pb_i", value = pr[[2]]); updateNumericInput(session, "pb_j", value = pr[[3]])
    }
  })

  pb <- reactive({
    p <- parse_pedigree(input$pb_ped)
    if (!is.null(p$error)) return(p)
    if (p$n > 200) return(list(error = "Rodokmen smí mít nejvýše 200 zvířat."))
    p$A <- tabularni_A(p$sire, p$dam)
    p
  })

  output$pb_err <- renderUI({ p <- pb(); if (!is.null(p$error)) err_box(p$error) })

  output$pb_pair <- renderUI({
    p <- pb(); req(is.null(p$error), input$pb_i, input$pb_j)
    i <- input$pb_i; j <- input$pb_j
    validate(need(i >= 1 && i <= p$n && j >= 1 && j <= p$n, "Zvolená zvířata musí být v rodokmenu."))
    A <- p$A
    if (i == j) {
      s <- p$sire[i]; d <- p$dam[i]
      txt <- if (!is.na(s) && !is.na(d)) {
        paste0("<i>A</i><sub>", i, i, "</sub> = 1 + ½<i>A</i><sub>", s, d, "</sub> = 1 + ½ · ", fmt(A[s, d], 3), " = ", fmt(A[i, i], 4),
               " &nbsp;(inbreeding <i>F</i><sub>", i, "</sub> = ", fmt(A[i, i] - 1, 4), ")")
      } else paste0("<i>A</i><sub>", i, i, "</sub> = 1 (alespoň jeden rodič je neznámý, inbreeding nelze zjistit), tj. <i>F</i><sub>", i, "</sub> = 0")
    } else {
      a <- max(i, j); b <- min(i, j); s <- p$sire[a]; d <- p$dam[a]
      t1 <- if (is.na(s)) "0 (otec neznámý)" else fmt(A[s, b], 4)
      t2 <- if (is.na(d)) "0 (matka neznámá)" else fmt(A[d, b], 4)
      txt <- paste0("<i>A</i><sub>", a, b, "</sub> = ½(<i>A</i><sub>", if (is.na(s)) "–" else s, b, "</sub> + <i>A</i><sub>", if (is.na(d)) "–" else d, b,
                    "</sub>) = ½(", t1, " + ", t2, ") = ", fmt(A[a, b], 4))
    }
    div(class = "formula-box", HTML(paste0("<b>Výpočet pro vybranou dvojici:</b> ", txt)))
  })

  output$pb_heat <- renderPlot({
    p <- pb(); req(is.null(p$error)); heat_plot(p$A, "Matice příbuznosti A", digits = 3)
  })

  output$pb_Atab <- renderTable({
    p <- pb(); req(is.null(p$error)); A <- p$A; dimnames(A) <- list(seq_len(p$n), seq_len(p$n)); fmt_mat(A, 4)
  }, rownames = TRUE, striped = TRUE, bordered = TRUE, align = "r")

  output$pb_F <- renderTable({
    p <- pb(); req(is.null(p$error))
    F <- diag(p$A) - 1
    data.frame(`Zvíře` = seq_len(p$n), Otec = ifelse(is.na(p$sire), "NA", p$sire), Matka = ifelse(is.na(p$dam), "NA", p$dam),
               `<i>A</i><sub>ii</sub>` = fmt(diag(p$A), 4), `<i>F</i> = <i>A</i><sub>ii</sub> − 1` = fmt(F, 4), `Inbrední` = ifelse(F > 1e-9, "ano", "ne"),
               check.names = FALSE, stringsAsFactors = FALSE)
  }, striped = TRUE, bordered = TRUE, align = "rccrrc", sanitize.text.function = function(x) x)

  output$pb_interp <- renderUI({
    p <- pb(); req(is.null(p$error))
    F <- diag(p$A) - 1; nin <- sum(F > 1e-9)
    div(class = "note-box", HTML(paste0(
      "<b>Interpretace:</b> Prvek <i>A</i><sub>ij</sub> říká, o kolik jsou si plemenné hodnoty zvířat <i>i</i> a <i>j</i> podobné (kovariance = <i>A</i><sub>ij</sub>σ²<sub>A</sub>). ",
      "Pro zvíře <i>i</i> s rodiči <i>s</i>, <i>d</i> platí <i>A</i><sub>ij</sub> = ½(<i>A</i><sub>sj</sub> + <i>A</i><sub>dj</sub>) a <i>A</i><sub>ii</sub> = 1 + ½<i>A</i><sub>sd</sub>; neznámý rodič přispívá nulou. ",
      if (nin > 0) paste0("V tomto rodokmenu je ", nin, " inbredních zvířat (diagonála větší než 1): jejich rodiče jsou příbuzní. ")
      else "V tomto rodokmenu nejsou žádná inbrední zvířata (diagonála je všude 1). ",
      "Příbuznost, kterou nelze vysledovat v rodokmenu, se ignoruje: zakladatelé jsou považováni za nepříbuzné.")))
  })

  output$pb_code <- renderUI({
    p <- pb(); req(is.null(p$error))
    txt <- paste0(
      "# Rodokmen (otec a matka pro zvířata 1 až ", p$n, ")\n",
      "sire <- ", vec_r(p$sire), "\n",
      "dam  <- ", vec_r(p$dam), "\n\n",
      "# Tabulková metoda pro matici aditivní příbuznosti A\n",
      "n <- length(sire)\n",
      "A <- matrix(0, n, n)\n",
      "for (i in seq_len(n)) {\n",
      "  s <- sire[i]; d <- dam[i]\n",
      "  if (i > 1) {\n",
      "    radek <- numeric(i - 1)\n",
      "    if (!is.na(s)) radek <- radek + A[s, 1:(i - 1)]\n",
      "    if (!is.na(d)) radek <- radek + A[d, 1:(i - 1)]\n",
      "    A[i, 1:(i - 1)] <- 0.5 * radek\n",
      "    A[1:(i - 1), i] <- A[i, 1:(i - 1)]\n",
      "  }\n",
      "  A[i, i] <- 1 + if (!is.na(s) && !is.na(d)) 0.5 * A[s, d] else 0\n",
      "}\n",
      "round(A, 4)\n",
      "F_inbreeding <- diag(A) - 1\n",
      "round(F_inbreeding, 4)"
    )
    r_code_details(txt, "Zobrazit R kód výpočtu (tabulková metoda pro A)")
  })

  # =================================================================
  # 1B. ANALÝZA DRAH
  # =================================================================
  observeEvent(input$pd_preset, {
    pr <- switch(input$pd_preset, po = c(1, 1, 0, 4), fs = c(2, 2, 0, 4), hs = c(1, 2, 0, 4),
                 cous = c(2, 4, 0, 4), dcous = c(4, 4, 0, 4), NULL)
    if (!is.null(pr)) {
      updateNumericInput(session, "pd_n1", value = pr[1]); updateNumericInput(session, "pd_L1", value = pr[2])
      updateNumericInput(session, "pd_n2", value = pr[3]); updateNumericInput(session, "pd_L2", value = pr[4])
    }
  })

  pd <- reactive({
    n1 <- nz(input$pd_n1); L1 <- nz(input$pd_L1, 1); n2 <- nz(input$pd_n2); L2 <- nz(input$pd_L2, 1); FA <- nz(input$pd_FA)
    c1 <- n1 * path_a(L1, FA); c2 <- n2 * path_a(L2, FA)
    list(c1 = c1, c2 = c2, a = c1 + c2, n1 = n1, L1 = L1, n2 = n2, L2 = L2, FA = FA)
  })

  output$pd_boxes <- renderUI({
    x <- pd()
    tagList(vbox("<i>a</i><sub>XY</sub> (aditivní příbuznost)", fmt(x$a, 4), COL["A"]),
            vbox("θ<sub>XY</sub> (koeficient příbuznosti genů)", fmt(x$a / 2, 4), COL["G"]),
            vbox("<i>F</i> potomka X a Y", fmt(x$a / 2, 4), COL["D"]))
  })

  output$pd_plot <- renderPlot({
    x <- pd()
    df <- data.frame(Skupina = factor(c(paste0("skupina 1 (", x$n1, "× L = ", x$L1, ")"), paste0("skupina 2 (", x$n2, "× L = ", x$L2, ")"), "celkem aₓᵧ"),
                                      levels = c(paste0("skupina 1 (", x$n1, "× L = ", x$L1, ")"), paste0("skupina 2 (", x$n2, "× L = ", x$L2, ")"), "celkem aₓᵧ")),
                     hodnota = c(x$c1, x$c2, x$a))
    ggplot(df, aes(Skupina, hodnota, fill = Skupina)) +
      geom_col(width = 0.55) + geom_text(aes(label = fmt(hodnota, 4)), vjust = -0.4) +
      scale_fill_manual(values = c(COL[["G"]], COL[["I"]], COL[["A"]])) +
      scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
      labs(title = "Příspěvky cest k aditivní příbuznosti", x = NULL, y = "příspěvek") +
      base_theme + theme(legend.position = "none")
  })

  output$pd_ref <- renderTable({
    data.frame(`Příbuzenský vztah` = c("zvíře samo se sebou (neinbrední)", "rodič – potomek", "plní sourozenci", "polosourozenci",
                                       "dvojití bratranci", "bratranci", "nepříbuzní zakladatelé"),
               `Cesty` = c("–", "1 cesta, L = 1", "2 cesty, L = 2", "1 cesta, L = 2", "4 cesty, L = 4", "2 cesty, L = 4", "žádná"),
               `<i>a</i><sub>XY</sub>` = c("1", "0,5", "0,5", "0,25", "0,25", "0,125", "0"),
               check.names = FALSE, stringsAsFactors = FALSE)
  }, striped = TRUE, bordered = TRUE, align = "llc", sanitize.text.function = function(x) x)

  output$pd_interp <- renderUI({
    x <- pd()
    div(class = "note-box", HTML(paste0(
      "<b>Interpretace:</b> Každá platná cesta spojuje zvířata přes společného předka (směr se změní právě jednou, žádné zvíře se neopakuje) a přispívá (½)<sup>L</sup>(1 + <i>F</i><sub>A</sub>). ",
      "Inbreeding potomka dvou příbuzných rodičů je polovina jejich příbuznosti: ", fmt(x$a / 2, 4), ". ",
      "Je-li společný předek sám inbrední, každá cesta se zvětší faktorem (1 + <i>F</i><sub>A</sub>); u větších rodokmenů je proto bezpečnější tabulková metoda (záložka 1A).")))
  })

  # =================================================================
  # 1C. INVERZE A^-1
  # =================================================================
  ai <- reactive({
    p <- pb(); if (!is.null(p$error)) return(p)
    h <- henderson_Ainv(p$sire, p$dam, p$A, details = TRUE)
    list(Ainv = h$Ainv, tab = h$tab, A = p$A, n = p$n, ok = isTRUE(all.equal(h$Ainv, solve(p$A), check.attributes = FALSE)))
  })

  output$ai_err <- renderUI({ x <- ai(); if (!is.null(x$error)) err_box(x$error) })

  output$ai_boxes <- renderUI({
    x <- ai(); req(is.null(x$error))
    nz0 <- mean(abs(x$Ainv) < 1e-12)
    tagList(vbox("A⁻¹ = solve(A)?", if (x$ok) "ano, shoda" else "NE", if (x$ok) "#2e7d32" else COL["D"]),
            vbox("nulových prvků v A⁻¹", paste0(fmt(100 * nz0, 1), " %"), COL["A"]),
            vbox("nulových prvků v A", paste0(fmt(100 * mean(abs(x$A) < 1e-12), 1), " %"), COL["G"]))
  })

  output$ai_heat <- renderPlot({
    x <- ai(); req(is.null(x$error)); heat_plot(x$Ainv, "Matice A⁻¹ (řídká)", digits = 2, diverging = TRUE)
  })

  output$ai_tab <- renderTable({
    x <- ai(); req(is.null(x$error)); t <- x$tab
    data.frame(`Zvíře` = t$zvire, Otec = ifelse(is.na(t$otec), "NA", t$otec), Matka = ifelse(is.na(t$matka), "NA", t$matka),
               `F otce` = ifelse(is.na(t$Fs), "–", fmt(t$Fs, 3)), `F matky` = ifelse(is.na(t$Fd), "–", fmt(t$Fd, 3)),
               `<i>d</i><sub>ii</sub>` = fmt(t$dii, 4), `α<sub>i</sub> = 1/<i>d</i><sub>ii</sub>` = fmt(1 / t$dii, 4), check.names = FALSE, stringsAsFactors = FALSE)
  }, striped = TRUE, bordered = TRUE, align = "rccccrr", sanitize.text.function = function(x) x)

  output$ai_tab2 <- renderTable({
    x <- ai(); req(is.null(x$error)); M <- x$Ainv; dimnames(M) <- list(seq_len(x$n), seq_len(x$n)); fmt_mat(M, 3)
  }, rownames = TRUE, striped = TRUE, bordered = TRUE, align = "r")

  output$ai_interp <- renderUI({
    x <- ai(); req(is.null(x$error))
    div(class = "note-box", HTML(paste0(
      "<b>Interpretace:</b> Rozptyl mendelovského štěpení <i>d</i><sub>ii</sub> je „nový“ příspěvek zvířete, který nemá po rodičích: ",
      "½ − ¼(<i>F</i><sub>s</sub> + <i>F</i><sub>d</sub>) při dvou známých rodičích, ¾ − ¼<i>F</i> při jednom, 1 při žádném. ",
      "Každé zvíře přičte do <b>A</b><sup>−1</sup> příspěvek α<sub>i</sub> = 1/<i>d</i><sub>ii</sub> na pozici (<i>i</i>, <i>i</i>), α<sub>i</sub>/4 na pozice rodičů, −α<sub>i</sub>/2 mezi zvířetem a každým rodičem a α<sub>i</sub>/4 mezi rodiči. ",
      "Nenulové prvky mají proto jen dvojice rodič–potomek a rodiče téhož potomka; přitom <b>A</b><sup>−1</sup> nese stejnou informaci jako <b>A</b> a lze ji sestavit bez invertování. ",
      "U skutečných populací (desítky tisíc až miliony zvířat) je to jediná použitelná cesta.")))
  })

  output$ai_code <- renderUI({
    p <- pb(); req(is.null(p$error))
    txt <- paste0(
      "# Rodokmen ze záložky 1A\n",
      "sire <- ", vec_r(p$sire), "\n",
      "dam  <- ", vec_r(p$dam), "\n\n",
      "# Sestavení A^-1 přímo z rodokmenu (Hendersonova pravidla)\n",
      "# (vyžaduje matici A ze záložky 1A pro koeficienty inbreedingu Fi)\n",
      "Fi <- diag(A) - 1\n",
      "n <- length(sire)\n",
      "Ainv <- matrix(0, n, n)\n",
      "for (i in seq_len(n)) {\n",
      "  s <- sire[i]; d <- dam[i]\n",
      "  Fs <- if (is.na(s)) 0 else Fi[s]\n",
      "  Fd <- if (is.na(d)) 0 else Fi[d]\n",
      "  dii <- if (!is.na(s) && !is.na(d)) 0.5 - 0.25 * (Fs + Fd)\n",
      "         else if (!is.na(s) || !is.na(d)) 0.75 - 0.25 * (Fs + Fd)\n",
      "         else 1\n",
      "  alpha <- 1 / dii\n",
      "  Ainv[i, i] <- Ainv[i, i] + alpha\n",
      "  for (p in c(s, d)) if (!is.na(p)) {\n",
      "    Ainv[p, p] <- Ainv[p, p] + alpha / 4\n",
      "    Ainv[i, p] <- Ainv[i, p] - alpha / 2\n",
      "    Ainv[p, i] <- Ainv[p, i] - alpha / 2\n",
      "  }\n",
      "  if (!is.na(s) && !is.na(d)) {\n",
      "    Ainv[s, d] <- Ainv[s, d] + alpha / 4\n",
      "    Ainv[d, s] <- Ainv[d, s] + alpha / 4\n",
      "  }\n",
      "}\n",
      "round(Ainv, 3)\n",
      "all.equal(Ainv, solve(A))  # ověření shody s numerickou inverzí"
    )
    r_code_details(txt, "Zobrazit R kód výpočtu (Hendersonova pravidla pro A⁻¹)")
  })

  # =================================================================
  # 2A. KALKULÁTOR HENDERSONOVÝCH ROVNIC
  # =================================================================
  observeEvent(input$bl_preset, {
    pr <- switch(input$bl_preset,
      ex3 = list("1 NA NA\n2 NA NA\n3 NA NA\n4 1 2\n5 3 2\n6 3 4", "4 1 200\n5 1 170\n6 1 180", 1 / 3),
      ex1 = list("1 NA NA\n2 NA NA\n3 NA NA\n4 NA NA\n5 NA NA", "1 1 5000\n2 1 6000\n3 1 7000\n4 1 8000\n5 1 9000", 0.25),
      ex2 = list("1 NA NA\n2 NA NA\n3 NA NA\n4 NA 3\n5 NA NA", "1 1 5000\n2 1 6000\n3 1 7000\n4 1 8000\n5 1 9000", 0.25),
      herds = list("1 NA NA\n2 NA NA\n3 1 2\n4 1 NA\n5 4 3\n6 5 2", "4 A 200\n5 A 170\n6 B 180", 0.25), NULL)
    if (!is.null(pr)) {
      updateTextAreaInput(session, "bl_ped", value = pr[[1]]); updateTextAreaInput(session, "bl_rec", value = pr[[2]])
      updateNumericInput(session, "bl_h2", value = pr[[3]])
    }
  })

  bl <- reactive({
    p <- parse_pedigree(input$bl_ped); if (!is.null(p$error)) return(p)
    if (p$n > 200) return(list(error = "Rodokmen smí mít nejvýše 200 zvířat."))
    r <- parse_records(input$bl_rec, p$n); if (!is.null(r$error)) return(r)
    h2 <- input$bl_h2
    if (is.null(h2) || is.na(h2) || h2 <= 0 || h2 >= 1) return(list(error = "Heritabilita musí ležet v intervalu (0; 1)."))
    fit <- tryCatch(blup_animal(p$sire, p$dam, r, h2), error = function(e) NULL)
    if (is.null(fit)) return(list(error = "Soustavu rovnic nelze vyřešit (zkontrolujte, zda jsou stáda a záznamy zadána správně)."))
    fit0 <- if (isTRUE(input$bl_cmp)) tryCatch(blup_animal(rep(NA_integer_, p$n), rep(NA_integer_, p$n), r, h2), error = function(e) NULL) else NULL
    list(p = p, r = r, fit = fit, fit0 = fit0, h2 = h2)
  })

  output$bl_err <- renderUI({ x <- bl(); if (!is.null(x$error)) err_box(x$error) })

  output$bl_boxes <- renderUI({
    x <- bl(); req(is.null(x$error))
    f <- x$fit; has <- f$nrec > 0
    tagList(vbox("λ = (1 − <i>h</i>²)/<i>h</i>²", fmt(f$lambda, 3), COL["A"]),
            vbox("zvířat v rodokmenu", x$p$n, "#444444"), vbox("záznamů", length(x$r$y), "#444444"),
            vbox("prům. <i>r</i>² zvířat se záznamem", fmt(mean(f$r2[has]), 3), COL["G"]),
            vbox("prům. <i>r</i>² zvířat bez záznamu", if (any(!has)) fmt(mean(f$r2[!has]), 3) else "–", COL["D"]))
  })

  bl_pheno <- reactive({
    x <- bl(); req(is.null(x$error))
    f <- x$fit; r <- x$r
    yadj <- r$y - f$b[match(r$herd, f$herds)]
    list(mean_y = tapply(r$y, factor(r$animal, levels = seq_len(x$p$n)), mean),
         dev = tapply(yadj, factor(r$animal, levels = seq_len(x$p$n)), mean))
  })

  output$bl_tab <- renderTable({
    x <- bl(); req(is.null(x$error)); f <- x$fit; ph <- bl_pheno()
    tb <- data.frame(`Zvíře` = seq_len(x$p$n), `Záznamů` = f$nrec,
                     `Fenotyp` = ifelse(is.na(ph$mean_y), "–", fmt(ph$mean_y, 1)),
                     `BLUP` = fmt(f$u, 2), `r²` = fmt(f$r2, 3), `r` = fmt(sqrt(pmax(f$r2, 0)), 3),
                     check.names = FALSE, stringsAsFactors = FALSE)
    if (!is.null(x$fit0)) tb$`BLUP (A = I)` <- fmt(x$fit0$u, 2)
    tb
  }, striped = TRUE, bordered = TRUE, align = "rcrrrr")

  output$bl_herds <- renderTable({
    x <- bl(); req(is.null(x$error))
    data.frame(`Stádo` = x$fit$herds, `BLUE` = fmt(x$fit$b, 2), check.names = FALSE, stringsAsFactors = FALSE)
  }, striped = TRUE, bordered = TRUE, align = "lr")

  output$bl_plot <- renderPlot({
    x <- bl(); req(is.null(x$error)); f <- x$fit; ph <- bl_pheno()
    n <- x$p$n
    df <- data.frame(zvire = factor(seq_len(n)), BLUP = f$u, r2 = f$r2, dev = as.numeric(ph$dev))
    g <- ggplot(df, aes(zvire, BLUP, fill = r2)) +
      geom_col(width = 0.6) + geom_hline(yintercept = 0) +
      geom_point(aes(y = dev, shape = "fenotyp očištěný o stádo"), size = 3, colour = COL["D"], na.rm = TRUE) +
      scale_fill_gradient(low = "#cfe3f1", high = COL[["A"]], limits = c(0, 1), breaks = c(0, 0.5, 1), name = "spolehlivost r²") +
      guides(fill = guide_colourbar(barwidth = 8)) +
      scale_shape_manual(values = c("fenotyp očištěný o stádo" = 18), name = NULL) +
      labs(title = "Předpověď plemenné hodnoty (BLUP) a očištěný fenotyp", x = "Zvíře", y = "BLUP / odchylka") +
      base_theme
    if (!is.null(x$fit0)) g <- g + geom_point(data = transform(df, b0 = x$fit0$u), aes(y = b0, colour = "BLUP při A = I"), size = 3, shape = 4, stroke = 1.3) +
      scale_colour_manual(values = c("BLUP při A = I" = "black"), name = NULL)
    g
  })

  output$bl_interp <- renderUI({
    x <- bl(); req(is.null(x$error)); f <- x$fit
    has <- f$nrec > 0
    txt <- paste0("Předpovědi jsou odchylky od stádních průměrů (BLUE) a jsou staženy k nule: při <i>h</i>² = ", fmt(x$h2, 2), " je λ = ", fmt(f$lambda, 2),
                  ", takže malá heritabilita znamená silnější stažení. ")
    if (any(!has)) txt <- paste0(txt, "Zvířata bez vlastního záznamu (", paste(which(!has), collapse = ", "),
                                 ") přesto dostala plemennou hodnotu: informace k nim přitekla přes <b>A</b><sup>−1</sup> od příbuzných s daty, ale jejich spolehlivost je nízká. ")
    if (!is.null(x$fit0)) txt <- paste0(txt, "Křížky ukazují předpověď při ignorování příbuznosti (<b>A</b> = <b>I</b>): příbuzenské vztahy posouvají předpovědi rodičů směrem k výkonu potomků a naopak. ")
    txt <- paste0(txt, "Spolehlivost <i>r</i>² = 1 − <i>C</i><sup>22</sup><sub>ii</sub>λ/<i>A</i><sub>ii</sub> roste s počtem záznamů zvířete a jeho příbuzných s daty a s <i>h</i>².")
    div(class = "note-box", HTML(paste0("<b>Interpretace:</b> ", txt)))
  })

  output$bl_code <- renderUI({
    x <- bl(); req(is.null(x$error))
    herds_str <- paste0("c(", paste0('"', x$r$herd, '"', collapse = ", "), ")")
    txt <- paste0(
      "# Rodokmen a záznamy\n",
      "sire   <- ", vec_r(x$p$sire), "\n",
      "dam    <- ", vec_r(x$p$dam), "\n",
      "animal <- ", vec_r(x$r$animal), "\n",
      "herd   <- factor(", herds_str, ")\n",
      "y      <- matrix(", vec_r(x$r$y), ", ncol = 1)\n",
      "h2     <- ", round(x$h2, 6), "\n",
      "lambda <- (1 - h2) / h2\n\n",
      "# Matice X (pevné efekty - stáda), Z (zvířata) a A^-1\n",
      "n <- length(sire)\n",
      "X <- model.matrix(~ 0 + herd)\n",
      "Z <- matrix(0, length(y), n)\n",
      "Z[cbind(seq_along(y), animal)] <- 1\n",
      "# A a Ainv spočítejte funkcemi ze záložek 1A a 1C (nebo Ainv <- solve(A))\n\n",
      "# Hendersonovy rovnice smíšeného modelu (MME)\n",
      "LS <- rbind(cbind(crossprod(X), crossprod(X, Z)),\n",
      "            cbind(crossprod(Z, X), crossprod(Z) + Ainv * lambda))\n",
      "PS <- rbind(crossprod(X, y), crossprod(Z, y))\n",
      "C   <- solve(LS)\n",
      "sol <- C %*% PS\n\n",
      "nb <- ncol(X)\n",
      "BLUE <- as.vector(sol[seq_len(nb)])\n",
      "BLUP <- as.vector(sol[-seq_len(nb)])\n",
      "r2   <- 1 - diag(C)[-seq_len(nb)] * lambda / diag(A)\n",
      "data.frame(zvire = 1:n, BLUP = round(BLUP, 2), r2 = round(r2, 3))"
    )
    r_code_details(txt, "Zobrazit R kód výpočtu (Hendersonovy rovnice / BLUP)")
  })

  # =================================================================
  # 2B. STAHOVÁNÍ K PRŮMĚRU
  # =================================================================
  sh <- reactive({
    y <- suppressWarnings(as.numeric(strsplit(trimws(gsub(",", ".", input$sh_y)), "[[:space:];]+")[[1]]))
    validate(need(length(y) >= 2 && !anyNA(y), "Zadejte alespoň dvě číselné hodnoty oddělené mezerou."))
    h2 <- input$sh_h2; lambda <- (1 - h2) / h2; n <- length(y)
    mu <- mean(y); u <- h2 * (y - mu)
    fit <- mme_solve(matrix(1, n, 1), diag(n), matrix(y, ncol = 1), diag(n), rep(1, n), lambda)
    list(y = y, mu = mu, h2 = h2, lambda = lambda, u = u, fit = fit)
  })

  output$sh_boxes <- renderUI({
    s <- sh()
    tagList(vbox("λ", fmt(s$lambda, 3), COL["A"]), vbox("průměr μ̂ (BLUE)", fmt(s$mu, 1), "#444444"),
            vbox("podíl odchylky v předpovědi", paste0(fmt(100 * s$h2, 0), " %"), COL["D"]))
  })

  output$sh_plot <- renderPlot({
    s <- sh(); rng <- range(s$y - s$mu); rng <- c(min(rng[1], -1), max(rng[2], 1))
    xs <- seq(rng[1], rng[2], length.out = 50)
    df <- do.call(rbind, lapply(c(0.1, 0.25, 0.5, 0.8), function(h) data.frame(x = xs, u = h * xs, h2 = paste0("h² = ", h))))
    pt <- data.frame(x = s$y - s$mu, u = s$u)
    ggplot(df, aes(x, u, colour = h2)) + geom_line(linewidth = 1) +
      geom_point(data = pt, aes(x, u), inherit.aes = FALSE, size = 4, shape = 18, colour = "black") +
      geom_abline(slope = 1, intercept = 0, linetype = "dotted", colour = "grey50") +
      labs(title = "Stahování k průměru: û = h²(y − μ̂)", subtitle = "kosočtverce = zvolené h², tečkovaně û = y − μ̂ (bez stažení)",
           x = "Odchylka fenotypu od průměru", y = "Předpověď plemenné hodnoty", colour = NULL) +
      base_theme
  })

  output$sh_tab <- renderTable({
    s <- sh()
    data.frame(`Zvíře` = seq_along(s$y), `Užitkovost` = fmt(s$y, 0), `Odchylka y − μ̂` = fmt(s$y - s$mu, 1),
               `BLUP = h²(y − μ̂)` = fmt(s$u, 1), `BLUP z Hendersonových rovnic` = fmt(s$fit$u, 1),
               `r²` = fmt(s$fit$r2, 3), check.names = FALSE, stringsAsFactors = FALSE)
  }, striped = TRUE, bordered = TRUE, align = "ccrrrr")

  output$sh_interp <- renderUI({
    s <- sh()
    div(class = "note-box", HTML(paste0(
      "<b>Interpretace:</b> U nepříbuzných zvířat s jedním záznamem je BLUP prostě <i>h</i>² krát odchylka od průměru; shoda se sloupcem z Hendersonových rovnic ukazuje, že MME dávají totéž. ",
      "Část odchylky je jen štěstí v prostředí a na potomky se nepřenese, proto se odchylka zmenšuje na ", fmt(100 * s$h2, 0), " %. ",
      "Zkuste <i>h</i>² = 0,5 (λ = 1, předpověď je polovina odchylky) a <i>h</i>² = 0,1 (jen desetina). Zvíře s 9000 kg (odchylka +2000 kg) má při <i>h</i>² = 0,25 předpověď +500 kg.")))
  })

  # =================================================================
  # 2C. SIMULACE
  # =================================================================
  sm <- eventReactive(input$sm_go, {
    set.seed(nz(input$sm_seed, 1) + 101 * nz(input$sm_go, 0))
    sim_blup_experiment(input$sm_gen, input$sm_per, input$sm_h2, input$sm_hd)
  }, ignoreNULL = FALSE)

  output$sm_boxes <- renderUI({
    s <- sm()
    tagList(vbox("cor(fenotyp, TBV)", fmt(s$cors["fenotyp"], 3), "#444444"),
            vbox("cor(fenotyp očištěný o stádo, TBV)", fmt(s$cors["fenotyp_stado"], 3), COL["G"]),
            vbox("cor(BLUP, TBV)", fmt(s$cors["BLUP"], 3), COL["A"]),
            vbox("prům. <i>r</i>² z rovnic", fmt(mean(s$r2), 3), COL["E"]),
            vbox("skutečné cor(BLUP, TBV)²", fmt(s$cors["BLUP"]^2, 3), COL["D"]))
  })

  output$sm_scatter <- renderPlot({
    s <- sm(); df <- data.frame(tbv = s$tbv, ebv = s$ebv)
    ggplot(df, aes(tbv, ebv)) + geom_point(alpha = 0.6) +
      geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
      labs(title = "BLUP a skutečná plemenná hodnota", x = "skutečná plemenná hodnota (TBV)", y = "předpověď BLUP") +
      theme_minimal(base_size = 13)
  })

  sm_rep_res <- eventReactive(input$sm_rep, {
    withProgress(message = "Opakuji simulaci...", value = 0, {
      set.seed(nz(input$sm_seed, 1) * 1000)
      out <- matrix(NA_real_, 50, 4, dimnames = list(NULL, c("fenotyp", "fenotyp_stado", "BLUP", "r2")))
      for (i in 1:50) {
        s <- sim_blup_experiment(input$sm_gen, input$sm_per, input$sm_h2, input$sm_hd)
        out[i, ] <- c(s$cors, mean(s$r2)); setProgress(i / 50)
      }
    })
    out
  })

  output$sm_rep_plot <- renderPlot({
    validate(need(nz(input$sm_rep, 0) > 0, "Stiskněte „Opakovat 50×“ pro zobrazení krabicového grafu."))
    o <- sm_rep_res()
    df <- data.frame(cor = as.vector(o[, 1:3]),
                     Metoda = factor(rep(c("fenotyp", "fenotyp očištěný o stádo", "BLUP"), each = nrow(o)),
                                     levels = c("fenotyp", "fenotyp očištěný o stádo", "BLUP")))
    ggplot(df, aes(Metoda, cor, fill = Metoda)) + geom_boxplot(width = 0.5) +
      scale_fill_manual(values = c("grey70", COL[["G"]], COL[["A"]])) +
      labs(title = "Korelace s TBV při 50 opakováních", x = NULL, y = "korelace s TBV") +
      base_theme + theme(legend.position = "none", axis.text.x = element_text(size = 9))
  })

  output$sm_table <- renderTable({
    validate(need(nz(input$sm_rep, 0) > 0, "Stiskněte „Opakovat 50×“ pro zobrazení souhrnné tabulky."))
    o <- sm_rep_res()
    data.frame(Metoda = c("fenotyp", "fenotyp očištěný o stádo", "BLUP"),
               `Průměr korelace s TBV` = fmt(colMeans(o[, 1:3]), 3), `Směrodatná odchylka` = fmt(apply(o[, 1:3], 2, sd), 3),
               check.names = FALSE, stringsAsFactors = FALSE)
  }, striped = TRUE, bordered = TRUE, align = "lcc")

  output$sm_interp <- renderUI({
    div(class = "note-box", HTML(paste0(
      "<b>Interpretace:</b> V simulaci známe skutečnou plemennou hodnotu (TBV), a můžeme proto ověřit, jak dobře ji BLUP předpoví. ",
      "BLUP se TBV přibližuje zřetelně lépe než samotný fenotyp i než fenotyp očištěný o stádo, protože využívá příbuzné a odděluje vliv stáda. ",
      "Spolehlivost <i>r</i>² z rovnic dobře odpovídá skutečnému kvadrátu korelace (u jednotlivého běhu se liší výběrovou chybou; tabulka a krabicový graf po 50 opakováních ukazují, jak moc). ",
      "Body v grafu leží v užším rozsahu než diagonála: předpovědi jsou záměrně staženy k průměru. Zvyšte heritabilitu nebo počet generací a sledujte růst přesnosti. ",
      "Tlačítko „Opakovat 50×“ spočítá rozdělení korelací.")))
  })

  # =================================================================
  # 2D. ODHADNUTELNOST A PŘÍMÉ VZORCE
  # =================================================================
  output$es_blue <- renderUI({
    y <- suppressWarnings(as.numeric(strsplit(trimws(gsub(",", ".", input$es_y)), "[[:space:];]+")[[1]]))
    validate(need(length(y) == 4 && !anyNA(y), "Zadejte čtyři číselné užitkovosti (A, A, B, B)."))
    y <- matrix(y, 4, 1)
    X <- matrix(c(1, 1, 0, 0, 0, 0, 1, 1), 4, 2)
    b <- solve(crossprod(X)) %*% crossprod(X, y)
    X3 <- cbind(1, X); LS <- crossprod(X3); PS <- crossprod(X3, y)
    rk <- qr(LS)$rank
    sing <- tryCatch({ solve(LS); "matice je regulární" }, error = function(e) "solve() selže: matice je singulární")
    LSb <- rbind(cbind(LS, c(0, 1, 1)), c(0, 1, 1, 0)); PSb <- rbind(PS, 0)
    ab <- solve(LSb) %*% PSb
    K <- rbind(c(1, 1, 0), c(1, 0, 1))
    k1 <- as.vector(K %*% ab[1:3]); k2 <- as.vector(K %*% (ginv_svd(LS) %*% PS))
    sol_g <- as.vector(ginv_svd(LS) %*% PS)
    tags$div(
      tags$p(HTML(paste0("<b>Rovnice bez celkového průměru</b> (pouze efekt stáda A a B): <b>b̂</b> = (<b>X'X</b>)<sup>−1</sup><b>X'y</b> = ", fmt(b[1], 0), " a ", fmt(b[2], 0),
                         ", tedy průměry stád (shoda s <code>lm(y ~ 0 + stado)</code>)."))),
      tags$p(HTML(paste0("<b>S celkovým průměrem μ</b> se přidá sloupec jedniček: hodnost <b>X'X</b> je ", rk, ", ale matice má 3 řádky, ", sing,
                         ". Součet sloupců stád je roven sloupci průměru, takže parametry (μ, S<sub>A</sub>, S<sub>B</sub>) nejsou jednoznačně odhadnutelné.")))
      , html_table(data.frame(`Řešení` = c("s podmínkou <i>S</i><sub>A</sub> + <i>S</i><sub>B</sub> = 0", "zobecněná inverze"),
                              `μ` = c(fmt(ab[1], 0), fmt(sol_g[1], 0)), `<i>S</i><sub>A</sub>` = c(fmt(ab[2], 0), fmt(sol_g[2], 0)), `<i>S</i><sub>B</sub>` = c(fmt(ab[3], 0), fmt(sol_g[3], 0)),
                              `μ + <i>S</i><sub>A</sub> (průměr stáda A)` = c(fmt(k1[1], 0), fmt(k2[1], 0)), `μ + <i>S</i><sub>B</sub> (průměr stáda B)` = c(fmt(k1[2], 0), fmt(k2[2], 0)),
                              check.names = FALSE, stringsAsFactors = FALSE)),
      tags$p(HTML("Obě řešení dávají jiná <i>S</i><sub>A</sub>, <i>S</i><sub>B</sub>, ale <b>stejné průměry stád</b>: smysl mají jen odhadnutelné kombinace parametrů."))
    )
  })

  es <- reactive({
    lines <- trimws(unlist(strsplit(input$es_sire, "\n"))); lines <- lines[nzchar(lines)]
    parts <- strsplit(lines, "[[:space:];]+")
    if (length(parts) < 3 || any(lengths(parts) != 4)) return(list(error = "Každý řádek musí mít čtyři hodnoty: potomek, otec, chov, užitkovost (alespoň 3 řádky)."))
    m <- do.call(rbind, parts); y <- suppressWarnings(as.numeric(sub(",", ".", m[, 4])))
    if (anyNA(y)) return(list(error = "Užitkovost musí být číslo."))
    if (is.na(input$es_Va) || is.na(input$es_Ve) || input$es_Va <= 0 || input$es_Ve <= 0) return(list(error = "Variance musí být kladné."))
    chov <- factor(m[, 3], levels = unique(m[, 3])); otec <- factor(m[, 2], levels = unique(m[, 2]))
    X <- sapply(levels(chov), function(l) as.numeric(chov == l)); X <- matrix(X, nrow = length(y))
    Z <- sapply(levels(otec), function(l) as.numeric(otec == l)); Z <- matrix(Z, nrow = length(y))
    res <- tryCatch(sire_direct_vs_mme(matrix(y, ncol = 1), X, Z, input$es_Va, input$es_Ve), error = function(e) NULL)
    if (is.null(res)) return(list(error = "Výpočet selhal (matice je singulární; zkontrolujte, že je v datech alespoň jeden společný otec napříč chovy)."))
    list(res = res, names = c(paste("chov", levels(chov)), paste("otec", levels(otec))))
  })

  output$es_err <- renderUI({ x <- es(); if (!is.null(x$error)) err_box(x$error) })

  output$es_tab <- renderTable({
    x <- es(); req(is.null(x$error))
    data.frame(Efekt = x$names, `Přímý vzorec` = fmt(x$res$direct, 3), `Hendersonovy rovnice (MME)` = fmt(x$res$mme, 3),
               `Rozdíl` = formatC(x$res$direct - x$res$mme, format = "e", digits = 1, decimal.mark = ","),
               check.names = FALSE, stringsAsFactors = FALSE)
  }, striped = TRUE, bordered = TRUE, align = "lrrr")

  output$es_interp <- renderUI({
    x <- es(); req(is.null(x$error))
    div(class = "note-box", HTML(paste0(
      "<b>Interpretace:</b> Přímé vzorce <b>b̂</b> = (<b>X'V</b><sup>−1</sup><b>X</b>)<sup>−1</sup><b>X'V</b><sup>−1</sup><b>y</b> a <b>û</b> = <b>GZ'V</b><sup>−1</sup>(<b>y</b> − <b>Xb̂</b>) vyžadují inverzi matice <b>V</b> o velikosti počtu záznamů; ",
      "Hendersonovy rovnice dávají <b>stejný výsledek</b> bez ní (rozdíly jsou jen na úrovni zaokrouhlení počítače). Rozptyl otcovských efektů u polosourozenců je ",
      "<i>V</i><sub>A</sub>/4. Při výchozích datech vychází chov 1 asi 776 kg, chov 2 asi 838 kg, nejlepší je otec 3 (+17 kg) a nejhorší otec 2 (−14 kg).")))
  })

  output$es_code <- renderUI({
    x <- es(); req(is.null(x$error))
    txt <- paste0(
      "# Sire model: přímé vzorce (GLS/BLUP) vs. Hendersonovy rovnice (MME)\n",
      "Va <- ", input$es_Va, "; Ve <- ", input$es_Ve, "\n",
      "# Matice X (chovy), Z (otcové) a vektor y z tabulky zadání\n",
      "R  <- diag(length(y)) * Ve\n",
      "G  <- diag(ncol(Z)) * (Va / 4)\n",
      "V  <- Z %*% G %*% t(Z) + R\n",
      "Vi <- solve(V)\n\n",
      "# 1) Přímé vzorce (vyžadují inverzi V)\n",
      "b_direct <- solve(t(X) %*% Vi %*% X) %*% (t(X) %*% Vi %*% y)\n",
      "u_direct <- G %*% t(Z) %*% Vi %*% (y - X %*% b_direct)\n\n",
      "# 2) Hendersonovy rovnice (bez inverze V)\n",
      "Ri <- solve(R)\n",
      "LS <- rbind(cbind(t(X) %*% Ri %*% X, t(X) %*% Ri %*% Z),\n",
      "            cbind(t(Z) %*% Ri %*% X, t(Z) %*% Ri %*% Z + solve(G)))\n",
      "PS <- rbind(t(X) %*% Ri %*% y, t(Z) %*% Ri %*% y)\n",
      "bu_mme <- as.vector(solve(LS) %*% PS)\n\n",
      "max(abs(c(b_direct, u_direct) - bu_mme))  # rozdíl je jen zaokrouhlení"
    )
    r_code_details(txt, "Zobrazit R kód výpočtu (přímé vzorce vs. MME)")
  })

  # =================================================================
  # 3A. MATICE G
  # =================================================================
  gm <- reactive({
    pm <- parse_matrix(input$gm_M); if (!is.null(pm$error)) return(pm)
    M <- pm$M
    p <- if (isTRUE(input$gm_pdata)) colMeans(M) / 2 else suppressWarnings(as.numeric(strsplit(trimws(gsub(",", ".", input$gm_p)), "[[:space:];]+")[[1]]))
    if (length(p) != ncol(M) || anyNA(p)) return(list(error = paste0("Zadejte ", ncol(M), " frekvencí alel (jedna na SNP).")))
    if (any(p < 0 | p > 1)) return(list(error = "Frekvence alel musí ležet v intervalu 0–1."))
    k <- 2 * sum(p * (1 - p))
    if (k <= 0) return(list(error = "Všechny SNP jsou monomorfní (p = 0 nebo 1); matici G nelze spočítat."))
    Z <- sweep(M, 2, 2 * p); G <- tcrossprod(Z) / k
    if (isTRUE(input$gm_reg)) G <- G + diag(0.01, nrow(G))
    list(M = M, p = p, Z = Z, k = k, G = G)
  })

  output$gm_err <- renderUI({ x <- gm(); if (!is.null(x$error)) err_box(x$error) })

  output$gm_boxes <- renderUI({
    x <- gm(); req(is.null(x$error)); d <- diag(x$G)
    tagList(vbox("zvířat × SNP", paste0(nrow(x$M), " × ", ncol(x$M)), "#444444"),
            vbox("<i>k</i> = 2Σ<i>p</i>(1 − <i>p</i>)", fmt(x$k, 3), COL["A"]),
            vbox("průměr diagonály G", fmt(mean(d), 3), COL["G"]),
            vbox("nejmenší / největší <i>G</i><sub>ii</sub>", paste0(fmt(min(d), 2), " / ", fmt(max(d), 2)), COL["D"]))
  })

  output$gm_heat <- renderPlot({
    x <- gm(); req(is.null(x$error)); G <- x$G; rownames(G) <- colnames(G) <- NULL
    heat_plot(G, "Genomická matice příbuznosti G", digits = 2, diverging = TRUE)
  })

  output$gm_Z <- renderTable({ x <- gm(); req(is.null(x$error)); fmt_mat(x$Z, 2) }, rownames = TRUE, striped = TRUE, bordered = TRUE, align = "r")
  output$gm_G <- renderTable({ x <- gm(); req(is.null(x$error)); fmt_mat(x$G, 3) }, rownames = TRUE, striped = TRUE, bordered = TRUE, align = "r")

  output$gm_interp <- renderUI({
    x <- gm(); req(is.null(x$error)); G <- x$G; off <- G[upper.tri(G)]
    div(class = "note-box", HTML(paste0(
      "<b>Interpretace:</b> Centrování <b>M</b> − 2<i>p</i> odečte očekávaný genotyp, takže zůstane jen odchylka od průměru populace; konstanta <i>k</i> zajistí, že průměr diagonály je zhruba 1 (stejné měřítko jako v <b>A</b>). ",
      "Kladné <i>G</i><sub>xy</sub> znamená, že zvířata sdílejí „neobvyklé“ genotypy stejným směrem; záporné, že jich sdílejí méně, než je průměr populace (zde nejnižší ", fmt(min(off), 3), "). ",
      "<i>G</i><sub>ii</sub> = 1 + <i>F</i><sub>G</sub> nese genomický inbreeding (zde ", fmt(min(diag(G)) - 1, 2), " až ", fmt(max(diag(G)) - 1, 2), "). ",
      "U čtyř zvířat a šesti SNP je výsledek velmi kolísavý; u skutečných dat s desítkami tisíc SNP je mnohem stabilnější. ",
      "Před invertováním se <b>G</b> regularizuje (0,95<b>G</b> + 0,05<b>A</b> nebo <b>G</b> + 0,01<b>I</b>), protože při lineárně závislých řádcích je singulární.")))
  })

  output$gm_code <- renderUI({
    x <- gm(); req(is.null(x$error))
    rows_str <- apply(x$M, 1, function(r) paste0("  c(", paste(r, collapse = ", "), ")"))
    M_str <- paste0("M <- rbind(\n", paste(rows_str, collapse = ",\n"), "\n)")
    p_str <- if (isTRUE(input$gm_pdata)) "p <- colMeans(M) / 2" else paste0("p <- ", vec_r(round(x$p, 4)))
    reg_str <- if (isTRUE(input$gm_reg)) "\nG <- G + diag(0.01, nrow(G))  # regularizace pro inverzi" else ""
    txt <- paste0(
      "# Matice genotypů M (0, 1, 2) a frekvence alely B\n",
      M_str, "\n",
      p_str, "\n\n",
      "# VanRaden (metoda 1): genomická matice příbuznosti G\n",
      "Z <- sweep(M, 2, 2 * p)\n",
      "k <- 2 * sum(p * (1 - p))\n",
      "G <- tcrossprod(Z) / k", reg_str, "\n",
      "round(G, 3)"
    )
    r_code_details(txt, "Zobrazit R kód výpočtu (VanRadenova matice G)")
  })

  # =================================================================
  # 3B. MENDELOVSKÉ ŠTĚPENÍ
  # =================================================================
  ms <- eventReactive(input$ms_go, {
    set.seed(nz(input$ms_seed, 1) + 53 * nz(input$ms_go, 0))
    sim_fullsibs(input$ms_n, input$ms_chr, input$ms_snp, input$ms_morgan)
  }, ignoreNULL = FALSE)

  output$ms_boxes <- renderUI({
    g <- ms()
    tagList(vbox("dvojic sourozenců", length(g), "#444444"), vbox("průměr G", fmt(mean(g), 3), COL["A"]),
            vbox("směrodatná odchylka", fmt(sd(g), 3), COL["D"]),
            vbox("minimum / maximum", paste0(fmt(min(g), 2), " / ", fmt(max(g), 2)), COL["G"]),
            vbox("rodokmen (A)", "0,500 pro všechny", "#444444"))
  })

  output$ms_hist <- renderPlot({
    g <- ms()
    ggplot(data.frame(g = g), aes(g)) +
      geom_histogram(bins = 25, fill = "grey70", colour = "white") +
      geom_vline(xintercept = 0.5, linetype = "dashed") +
      labs(title = "Genomická příbuznost plných sourozenců", x = "genomická příbuznost plných sourozenců (G)", y = "počet dvojic") +
      theme_minimal(base_size = 13)
  })

  output$ms_interp <- renderUI({
    g <- ms()
    div(class = "note-box", HTML(paste0(
      "<b>Interpretace:</b> Rodokmen přisuzuje všem plným sourozencům stejnou příbuznost 0,5, ale ve skutečnosti každý zdědil od rodičů jiné úseky chromozomů. ",
      "Průměr <b>G</b> (", fmt(mean(g), 3), ") se s očekáváním shoduje, jednotlivé dvojice se ale liší od ", fmt(min(g), 2), " do ", fmt(max(g), 2),
      ". To je mendelovské štěpení, které tvoří polovinu genetické variance uvnitř rodiny a které BLUP z rodokmenu nevidí. ",
      "Rozptyl je tím větší, čím méně nezávislých segmentů genomu (méně chromozomů, kratší chromozomy, menší počet crossoverů) sourozenci dědí; zkuste snížit počet chromozomů nebo délku v Morganech.")))
  })

  # =================================================================
  # 3C. GBLUP vs BLUP
  # =================================================================
  gb <- eventReactive(input$gb_go, {
    withProgress(message = "Simuluji genom a rodokmen...", value = 0.2, {
      set.seed(nz(input$gb_seed, 1) + 7 * nz(input$gb_go, 0))
      r <- sim_gblup_experiment(input$gb_gen, input$gb_per, input$gb_chr, input$gb_snp, 0.9, input$gb_h2)
      setProgress(1)
    })
    r
  })

  output$gb_err <- renderUI({
    if (nz(input$gb_go, 0) == 0) {
      div(class = "note-box", HTML("Nastavte parametry a stiskněte <b>Spustit simulaci</b>. Výpočet může trvat několik sekund."))
    } else {
      s <- gb()
      if (!is.null(s$error)) err_box(s$error)
    }
  })

  output$gb_boxes <- renderUI({
    s <- gb(); req(is.null(s$error)); k <- s$kand
    tagList(vbox("cor(BLUP, TBV), kandidáti", fmt(s$corA, 3), COL["G"]), vbox("cor(GBLUP, TBV), kandidáti", fmt(s$corG, 3), COL["A"]),
            vbox("prům. <i>r</i>² BLUP", fmt(mean(s$r2A[k]), 3), COL["G"]), vbox("prům. <i>r</i>² GBLUP", fmt(mean(s$r2G[k]), 3), COL["A"]),
            vbox("směrnice TBV na GBLUP", fmt(s$slopeG, 2), COL["D"]))
  })

  output$gb_scatter <- renderPlot({
    s <- gb(); req(is.null(s$error)); k <- s$kand
    d <- rbind(data.frame(metoda = "BLUP (A)", tbv = s$tbv[k], pred = s$uA[k]), data.frame(metoda = "GBLUP (G)", tbv = s$tbv[k], pred = s$uG[k]))
    ggplot(d, aes(tbv, pred)) + geom_point(alpha = 0.6) + geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
      facet_wrap(~metoda) + labs(title = "Kandidáti bez fenotypu", x = "skutečná plemenná hodnota (TBV)", y = "předpověď") +
      theme_minimal(base_size = 13)
  })

  output$gb_AG <- renderPlot({
    s <- gb(); req(is.null(s$error)); n <- s$n
    idx <- which(upper.tri(s$A)); idx <- if (length(idx) > 3000) sample(idx, 3000) else idx
    ggplot(data.frame(A = s$A[idx], G = s$G[idx]), aes(A, G)) + geom_point(alpha = 0.3) +
      geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
      labs(title = "Příbuznost z rodokmenu a z genotypů", x = "příbuznost z rodokmenu (A)", y = "příbuznost z genotypů (G)") +
      theme_minimal(base_size = 13)
  })

  output$gb_table <- renderTable({
    s <- gb(); req(is.null(s$error)); k <- s$kand
    data.frame(Metoda = c("BLUP (matice A)", "GBLUP (matice G)"),
               `Korelace s TBV` = fmt(c(s$corA, s$corG), 3),
               `Průměrná spolehlivost r²` = fmt(c(mean(s$r2A[k]), mean(s$r2G[k])), 3),
               `Směrnice TBV na předpověď` = fmt(c(s$slopeA, s$slopeG), 2),
               check.names = FALSE, stringsAsFactors = FALSE)
  }, striped = TRUE, bordered = TRUE, align = "lccc")

  gb_rep_res <- eventReactive(input$gb_rep, {
    withProgress(message = "Opakuji simulaci...", value = 0, {
      set.seed(nz(input$gb_seed, 1) * 1000)
      out <- matrix(NA_real_, 10, 2, dimnames = list(NULL, c("BLUP", "GBLUP")))
      for (i in 1:10) {
        s <- sim_gblup_experiment(input$gb_gen, input$gb_per, input$gb_chr, input$gb_snp, 0.9, input$gb_h2)
        if (is.null(s$error)) out[i, ] <- c(s$corA, s$corG)
        setProgress(i / 10)
      }
    })
    out
  })

  output$gb_rep_plot <- renderPlot({
    validate(need(nz(input$gb_rep, 0) > 0, "Stiskněte „Opakovat 10×“ pro zobrazení rozdělení korelací."))
    o <- gb_rep_res()
    o <- o[stats::complete.cases(o), , drop = FALSE]
    validate(need(nrow(o) > 0, "Žádný z 10 běhů se nepodařilo vyřešit (numerická singularita)."))
    df <- data.frame(cor = as.vector(o), Metoda = factor(rep(c("BLUP (A)", "GBLUP (G)"), each = nrow(o)), levels = c("BLUP (A)", "GBLUP (G)")))
    ggplot(df, aes(Metoda, cor, fill = Metoda)) + geom_boxplot(width = 0.45) + geom_jitter(width = 0.08, alpha = 0.5) +
      scale_fill_manual(values = c(COL[["G"]], COL[["A"]])) +
      labs(title = "Korelace s TBV u kandidátů při 10 opakováních", x = NULL, y = "korelace s TBV") +
      theme_minimal(base_size = 13) + theme(legend.position = "none")
  })

  output$gb_interp <- renderUI({
    req(nz(input$gb_go, 0) > 0)
    div(class = "note-box", HTML(paste0(
      "<b>Interpretace:</b> Obě metody používají tytéž fenotypy a tytéž kandidáty; liší se jen maticí příbuznosti (<b>A</b><sup>−1</sup> proti <b>G</b><sup>−1</sup> v Hendersonových rovnicích). ",
      "<b>G</b> zachytí skutečný podíl sdílených úseků genomu (mendelovské štěpení), a proto GBLUP u mladých zvířat bez záznamu obvykle předpoví plemennou hodnotu přesněji. ",
      "Rozdíl v jedné simulaci je ale zatížen výběrovou chybou; tlačítko „Opakovat 10×“ ukáže, jak se obě metody chovají v opakovaných pokusech. ",
      "Směrnice regrese TBV na předpověď blízká 1 znamená nevychýlenou předpověď, hodnoty výrazně pod 1 přeceňování. Heritabilita a velikost trénovací populace přesnost zvyšují.")))
  })

  # =================================================================
  # 3D. PŘESNOST A GENOMICKÁ SELEKCE
  # =================================================================
  output$ac_boxes <- renderUI({
    r <- acc_daetwyler(input$ac_N, input$ac_h2, input$ac_Me)
    tagList(vbox("očekávaná přesnost <i>r</i>", fmt(r, 3), COL["A"]), vbox("spolehlivost <i>r</i>²", fmt(r^2, 3), COL["G"]),
            vbox("<i>N</i>", format(input$ac_N, big.mark = " "), "#444444"))
  })

  output$ac_plot <- renderPlot({
    N <- seq(100, 20000, by = 100)
    d <- expand.grid(N = N, Me = c(100, 500, 2000))
    d$r <- acc_daetwyler(d$N, input$ac_h2, d$Me); d$Me <- factor(d$Me)
    pt <- data.frame(N = input$ac_N, r = acc_daetwyler(input$ac_N, input$ac_h2, input$ac_Me))
    ggplot(d, aes(N, r, colour = Me)) + geom_line(linewidth = 1) +
      geom_point(data = pt, aes(N, r), inherit.aes = FALSE, size = 4.5, shape = 18) +
      scale_y_continuous(limits = c(0, 1)) +
      labs(title = paste0("Přesnost genomické předpovědi (h² = ", fmt(input$ac_h2, 2), ")"), subtitle = "kosočtverec = zvolené N a Me",
           x = "velikost referenční populace N", y = "očekávaná přesnost r", colour = "Me") +
      base_theme
  })

  output$ac_dg <- renderUI({
    g1 <- dG_year(input$ac_i, input$ac_r1, input$ac_sA, input$ac_L1)
    g2 <- dG_year(input$ac_i, input$ac_r2, input$ac_sA, input$ac_L2)
    tagList(h4(HTML("Roční genetický pokrok Δ<i>G</i> = <i>i</i> · <i>r</i> · σ<sub>A</sub> / <i>L</i>")),
            vbox("ΔG/rok – rodokmen", fmt(g1, 3), COL["G"]), vbox("ΔG/rok – genomika", fmt(g2, 3), COL["A"]),
            vbox("poměr genomika / rodokmen", fmt(g2 / g1, 2), COL["D"]))
  })

  output$ac_interp <- renderUI({
    div(class = "note-box", HTML(paste0(
      "<b>Interpretace:</b> Přesnost roste s velikostí referenční populace <i>N</i> a s <i>h</i>², ale zpomaleně, a klesá s efektivním počtem segmentů genomu <i>M</i><sub>e</sub>. ",
      "Úzké, intenzivně šlechtěné populace (malé <i>M</i><sub>e</sub>) potřebují menší referenční populaci. Vzorec je orientační (Daetwyler et al., 2008). ",
      "Genomická selekce zrychluje pokrok dvěma způsoby: zvyšuje přesnost <i>r</i> u mladých zvířat a zkracuje generační interval <i>L</i>, protože se nečeká na potomstvo. ",
      "Při výchozích hodnotách (<i>r</i> 0,40 → 0,70, <i>L</i> 5 → 2,5 roku) je pokrok 3,5krát větší; skutečné zvýšení závisí na populaci a programu. ",
      "Referenční populaci je nutné průběžně doplňovat, jinak se kandidáti vzdalují a přesnost klesá.")))
  })

  # =================================================================
  # 3E. SDRUŽENÁ MATICE H (ssGBLUP)
  # =================================================================
  ss <- reactive({
    p <- parse_pedigree(input$ss_ped); if (!is.null(p$error)) return(p)
    if (p$n > 100) return(list(error = "Rodokmen smí mít nejvýše 100 zvířat."))
    g_ids <- suppressWarnings(as.integer(strsplit(trimws(input$ss_geno_ids), "[[:space:],;]+")[[1]]))
    if (length(g_ids) < 2 || anyNA(g_ids) || any(g_ids < 1 | g_ids > p$n) || anyDuplicated(g_ids)) {
      return(list(error = "Zadejte alespoň dvě unikátní čísla genotypovaných zvířat z rodokmenu."))
    }
    pm <- parse_matrix(input$ss_M); if (!is.null(pm$error)) return(pm)
    M <- pm$M
    if (nrow(M) != length(g_ids)) {
      return(list(error = paste0("Počet řádků matice M (", nrow(M), ") musí odpovídat počtu genotypovaných zvířat (", length(g_ids), ").")))
    }
    r <- parse_records(input$ss_rec, p$n); if (!is.null(r$error)) return(r)
    h2 <- input$ss_h2
    if (is.null(h2) || is.na(h2) || h2 <= 0 || h2 >= 1) return(list(error = "Heritabilita musí ležet v intervalu (0; 1)."))

    A <- tabularni_A(p$sire, p$dam)
    freq <- colMeans(M) / 2
    k <- 2 * sum(freq * (1 - freq))
    if (k <= 0) return(list(error = "Všechny SNP jsou monomorfní; matici G nelze spočítat."))
    G <- genomicka_G(M, freq)
    w <- nz(input$ss_w, 0.05)

    resH <- tryCatch(matice_H(A, G, g_ids, w = w), error = function(e) NULL)
    if (is.null(resH)) return(list(error = "Výpočet matice H selhal (zkuste zvýšit váhu regularizace w)."))

    herd <- factor(r$herd, levels = unique(r$herd))
    X <- sapply(levels(herd), function(l) as.numeric(herd == l))
    X <- matrix(X, nrow = length(herd), dimnames = list(NULL, levels(herd)))
    Z <- matrix(0, length(r$y), p$n); Z[cbind(seq_along(r$y), r$animal)] <- 1
    lambda <- (1 - h2) / h2

    fitA <- tryCatch(mme_solve(X, Z, matrix(r$y, ncol = 1), resH$Ainv, diag(A), lambda), error = function(e) NULL)
    fitH <- tryCatch(mme_solve(X, Z, matrix(r$y, ncol = 1), resH$Hinv, diag(resH$H), lambda), error = function(e) NULL)
    if (is.null(fitA) || is.null(fitH)) return(list(error = "Soustavu smíšených rovnic nelze vyřešit."))

    ok_inv <- isTRUE(all.equal(resH$Hinv, solve(resH$H), tolerance = 1e-6, check.attributes = FALSE))
    list(p = p, r = r, M = M, g_ids = g_ids, w = w, h2 = h2, lambda = lambda,
         A = A, G = G, resH = resH, fitA = fitA, fitH = fitH, ok_inv = ok_inv)
  })

  output$ss_err <- renderUI({ x <- ss(); if (!is.null(x$error)) err_box(x$error) })

  output$ss_boxes <- renderUI({
    x <- ss(); req(is.null(x$error))
    n1 <- length(x$resH$idx1); n2 <- length(x$resH$idx2)
    max_d <- max(abs(x$resH$H - x$A))
    tagList(
      vbox("negenotypovaných (blok 1)", n1, "#444444"),
      vbox("genotypovaných (blok 2)", n2, COL["A"]),
      vbox("max |<b>H</b> − <b>A</b>|", fmt(max_d, 3), COL["D"]),
      vbox("<b>H</b>⁻¹ = solve(<b>H</b>)?", if (x$ok_inv) "ano, shoda" else "odchylka", if (x$ok_inv) "#2e7d32" else COL["D"])
    )
  })

  output$ss_heat_H <- renderPlot({
    x <- ss(); req(is.null(x$error))
    heat_plot(x$resH$H, "Sdružená matice příbuznosti H", digits = 2)
  })

  output$ss_heat_diff <- renderPlot({
    x <- ss(); req(is.null(x$error))
    heat_plot(x$resH$H - x$A, "Rozdíl H − A (přenos genomiky do rodokmenu)", digits = 2, diverging = TRUE)
  })

  output$ss_heat_invdiff <- renderPlot({
    x <- ss(); req(is.null(x$error))
    heat_plot(x$resH$Hinv - x$resH$Ainv, "Rozdíl H⁻¹ − A⁻¹ (změna jen v bloku 2)", digits = 2, diverging = TRUE)
  })

  output$ss_tab <- renderTable({
    x <- ss(); req(is.null(x$error))
    n <- x$p$n
    geno_flag <- ifelse(seq_len(n) %in% x$g_ids, "ano (blok 2)", "ne (blok 1)")
    data.frame(
      `Zvíře` = seq_len(n),
      `Genotyp` = geno_flag,
      `BLUP (A)` = fmt(x$fitA$u, 2),
      `ssGBLUP (H)` = fmt(x$fitH$u, 2),
      `r² (A)` = fmt(x$fitA$r2, 3),
      `r² (H)` = fmt(x$fitH$r2, 3),
      check.names = FALSE, stringsAsFactors = FALSE
    )
  }, striped = TRUE, bordered = TRUE, align = "clrrrr")

  output$ss_Htab <- renderTable({
    x <- ss(); req(is.null(x$error))
    H <- x$resH$H; dimnames(H) <- list(seq_len(x$p$n), seq_len(x$p$n))
    fmt_mat(H, 3)
  }, rownames = TRUE, striped = TRUE, bordered = TRUE, align = "r")

  output$ss_interp <- renderUI({
    x <- ss(); req(is.null(x$error))
    div(class = "note-box", HTML(paste0(
      "<b>Interpretace:</b> Metoda <b>ssGBLUP</b> (Legarra et al., 2009) spojuje rodokmen všech zvířat s genotypy jen části populace. ",
      "V grafu <b>H − A</b> vidíte, že genomická informace nezměnila jen genotypovaná zvířata (blok 2: ", paste(x$g_ids, collapse = ", "),
      "), ale přes rodokmen „protekla“ i do příbuznosti negenotypovaných předků (blok 1). ",
      "Naopak v grafu <b>H⁻¹ − A⁻¹</b> jsou nenulové změny <b>pouze v bloku genotypovaných zvířat</b> (<b>G</b><sub>w</sub>⁻¹ − <b>A</b><sub>22</sub>⁻¹). ",
      "Díky tomu není potřeba invertovat celou matici <b>H</b> a ssGBLUP lze počítat i pro miliony zvířat v praxi.")))
  })

  output$ss_code <- renderUI({
    x <- ss(); req(is.null(x$error))
    rows_str <- apply(x$M, 1, function(r) paste0("  c(", paste(r, collapse = ", "), ")"))
    M_str <- paste0("M <- rbind(\n", paste(rows_str, collapse = ",\n"), "\n)")
    herds_str <- paste0("c(", paste0('"', x$r$herd, '"', collapse = ", "), ")")
    txt <- paste0(
      "# Rodokmen všech zvířat a genotypy M jen pro blok 2\n",
      "sire     <- ", vec_r(x$p$sire), "\n",
      "dam      <- ", vec_r(x$p$dam), "\n",
      "geno_ids <- ", vec_r(x$g_ids), "\n",
      M_str, "\n",
      "w <- ", x$w, "  # váha rodokmenu při regularizaci Gw\n\n",
      "# 1) Matice A (tabulková metoda ze záložky 1A) a G (VanRaden ze záložky 3A)\n",
      "p <- colMeans(M) / 2\n",
      "Z_snp <- sweep(M, 2, 2 * p)\n",
      "G <- tcrossprod(Z_snp) / (2 * sum(p * (1 - p)))\n\n",
      "# 2) Sdružená matice H^-1 (Legarra et al., 2009)\n",
      "A22 <- A[geno_ids, geno_ids]\n",
      "Gw  <- (1 - w) * G + w * A22\n",
      "Hinv <- solve(A)\n",
      "Hinv[geno_ids, geno_ids] <- Hinv[geno_ids, geno_ids] + (solve(Gw) - solve(A22))\n\n",
      "# 3) ssGBLUP: stejné Hendersonovy rovnice jako v 2A, jen s Hinv místo Ainv\n",
      "animal <- ", vec_r(x$r$animal), "; herd <- factor(", herds_str, ")\n",
      "y <- matrix(", vec_r(x$r$y), ", ncol = 1); lambda <- (1 - ", round(x$h2, 6), ") / ", round(x$h2, 6), "\n",
      "X <- model.matrix(~ 0 + herd)\n",
      "Z <- matrix(0, length(y), length(sire)); Z[cbind(seq_along(y), animal)] <- 1\n",
      "LS <- rbind(cbind(crossprod(X), crossprod(X, Z)),\n",
      "            cbind(crossprod(Z, X), crossprod(Z) + Hinv * lambda))\n",
      "sol <- solve(LS) %*% rbind(crossprod(X, y), crossprod(Z, y))\n",
      "ssGBLUP <- as.vector(sol[-seq_len(ncol(X))])\n",
      "round(ssGBLUP, 2)"
    )
    r_code_details(txt, "Zobrazit R kód výpočtu (matice H⁻¹ a ssGBLUP)")
  })

  # =================================================================
  # 4. PŘEHLED
  # =================================================================
  output$ref_table <- renderTable({
    data.frame(
      Pojem = c("Aditivní příbuznost", "Kovariance plemenných hodnot", "Inbreeding", "Tabulková metoda (mimo diagonálu)", "Tabulková metoda (diagonála)",
                "Analýza drah", "Rozptyl mendelovského štěpení <i>d</i><sub>ii</sub>", "Model", "Hendersonovy rovnice", "Stažení při jednom záznamu",
                "Spolehlivost", "Přímý výpočet BLUE a BLUP", "Matice G (VanRaden)", "GBLUP", "Přesnost genomické předpovědi",
                "Genetický pokrok za rok", "ssGBLUP"),
      Vzorec = c("<i>a</i><sub>XY</sub> = 2θ<sub>XY</sub>", "cov(<i>a</i><sub>X</sub>, <i>a</i><sub>Y</sub>) = <i>a</i><sub>XY</sub> σ²<sub>A</sub>",
                 "<i>F</i><sub>X</sub> = θ<sub>SD</sub> = ½ <i>a</i><sub>SD</sub>", "<i>A</i><sub>ij</sub> = ½(<i>A</i><sub>sj</sub> + <i>A</i><sub>dj</sub>), <i>j</i> &lt; <i>i</i>",
                 "<i>A</i><sub>ii</sub> = 1 + ½ <i>A</i><sub>sd</sub> = 1 + <i>F</i><sub>i</sub>",
                 "<i>a</i><sub>XY</sub> = Σ (½)<sup>L</sup> (1 + <i>F</i><sub>A</sub>)", "½ − ¼(<i>F</i><sub>s</sub> + <i>F</i><sub>d</sub>) / ¾ − ¼<i>F</i> / 1 (dva / jeden / žádný známý rodič)",
                 "<b>y</b> = <b>Xb</b> + <b>Zu</b> + <b>e</b>, var(<b>u</b>) = <b>A</b>σ²<sub>A</sub>, var(<b>e</b>) = <b>I</b>σ²<sub>e</sub>",
                 "[<b>X'X</b>, <b>X'Z</b>; <b>Z'X</b>, <b>Z'Z</b> + λ<b>A</b>⁻¹][<b>b̂</b>; <b>û</b>] = [<b>X'y</b>; <b>Z'y</b>], λ = σ²<sub>e</sub>/σ²<sub>A</sub> = (1 − <i>h</i>²)/<i>h</i>²",
                 "<i>û</i><sub>i</sub> = <i>h</i>²(<i>y</i><sub>i</sub> − μ̂)", "<i>r</i>² = 1 − PEV/σ²<sub>A</sub> = 1 − <i>C</i>²²<sub>ii</sub> λ / <i>A</i><sub>ii</sub>",
                 "<b>b̂</b> = (<b>X'V</b>⁻¹<b>X</b>)⁻¹<b>X'V</b>⁻¹<b>y</b>, <b>û</b> = <b>GZ'V</b>⁻¹(<b>y</b> − <b>Xb̂</b>), <b>V</b> = <b>ZGZ'</b> + <b>R</b>",
                 "<b>G</b> = <b>ZZ'</b>/<i>k</i>, <b>Z</b> = <b>M</b> − 2<b>p</b>, <i>k</i> = 2Σ <i>p</i><sub>j</sub>(1 − <i>p</i><sub>j</sub>)",
                 "stejné MME s <b>G</b>⁻¹ místo <b>A</b>⁻¹; <i>r</i>²<sub>i</sub> = 1 − <i>C</i>²²<sub>ii</sub> λ / <i>G</i><sub>ii</sub>",
                 "<i>r</i> ≈ √[<i>N</i> <i>h</i>² / (<i>N</i> <i>h</i>² + <i>M</i><sub>e</sub>)]", "Δ<i>G</i> = <i>i</i> <i>r</i> σ<sub>A</sub> / <i>L</i>",
                 "<b>H</b>⁻¹ = <b>A</b>⁻¹ + [0, 0; 0, <b>G</b>⁻¹ − <b>A</b>⁻¹<sub>22</sub>]"),
      stringsAsFactors = FALSE)
  }, striped = TRUE, bordered = TRUE, align = "ll", sanitize.text.function = function(x) x)

  output$ref_AG <- renderTable({
    data.frame(` ` = c("Zdroj", "Příbuznost", "Plní sourozenci", "Mládě bez záznamu", "Přesnost u mláďat", "Podmínka"),
               `Klasický BLUP (A)` = c("rodokmen", "očekávaná (průměr)", "všichni 0,5", "podle rodičů", "nízká", "úplný rodokmen"),
               `GBLUP (G)` = c("SNP genotypy", "skutečná (realizovaná)", "kolem 0,5, každá dvojice jiná", "podle rodičů i vlastního genotypu", "vyšší", "genotypy a referenční populace"),
               check.names = FALSE, stringsAsFactors = FALSE)
  }, striped = TRUE, bordered = TRUE, align = "lll")
}

shinyApp(ui, server)
