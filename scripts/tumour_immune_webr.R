# =============================================================================
# T cells vs. tumour: an agent-based immune-oncology model
# Interactive in-browser version: R (via webR) + plotly. No Shiny, no server-side R.
#
# Adapted from the Agents.jl predator-prey (sheep-wolf-grass) example:
#   https://juliadynamics.github.io/Agents.jl/v5.6/examples/predator_prey/
#   sheep  -> tumour cells      (prey: consume nutrient, divide)
#   wolves -> cytotoxic T cells (predators: hunt and kill tumour cells)
#   grass  -> nutrient/oxygen supply from the vasculature
#
# HOW IT WORKS
#   This script writes ONE HTML page. When the page is opened, it starts webR
#   (R compiled to WebAssembly) in the viewer's browser, loads the model code
#   below, and runs the simulation there. Parameter sliders, scenario presets,
#   Play / Pause / Step / Run N all work live; plots are drawn with plotly.js
#   (inlined from the R plotly package). The time axis grows as the
#   simulation advances.
#
#   * Setup controls (grid size, initial cell numbers, seed) restart the model.
#   * All other parameters, including therapy, apply immediately to the
#     running simulation, e.g. switch the checkpoint inhibitor on mid-run.
#
# OPENING THE PAGE
#   The page downloads webR from its CDN (webr.r-wasm.org), so the viewer needs
#   an internet connection (~20 MB on first load, then cached). Double-clicking
#   the HTML file works in Chromium-based browsers (Chrome, Edge); for other
#   browsers or for sharing, host it on any web server, e.g. GitHub Pages, or
#   preview locally with servr::httd() from the folder containing the HTML.
#
# Run with:  source("tumour_immune_webr.R")
# Packages:  jsonlite, plotly (only to inline plotly.js); optional: servr
# =============================================================================

library(jsonlite)

# ---- SETTINGS ----------------------------------------------------------------
out_file     <- "tumour_immune_webr.html"
webr_version <- "v0.6.0"          # webR release loaded by the page
open_after   <- interactive()     # preview in a browser when finished

# Scenario presets (only the parameters that differ from `default_params`).
scenarios <- list(
  "Equilibrium (immune control)" = list(
    desc = "T cells hold the tumour in check: tumour and T-cell numbers fluctuate around a steady level.",
    params = list()
  ),
  "Elimination (strong immune response)" = list(
    desc = "Strong T-cell recruitment clears the tumour, after which the T cells die off.",
    params = list(recruit = 8)
  ),
  "Escape (T-cell exhaustion)" = list(
    desc = "T cells exhaust after only 2 kills, so exhausted (grey) T cells accumulate and the tumour escapes control.",
    params = list(recruit = 1, exhaustion_limit = 2)
  ),
  "Escape + checkpoint inhibitor at step 200" = list(
    desc = "As in Escape, but an anti-PD-1 checkpoint inhibitor starts at step 200 and reinvigorates exhausted T cells.",
    params = list(recruit = 1, exhaustion_limit = 2, therapy = TRUE, therapy_start = 200,
                  therapy_kill_boost = 1.6, therapy_exh_mult = 4)
  ),
  "Escape + weaker therapy (partial response)" = list(
    desc = "A weaker checkpoint inhibitor shrinks the tumour, which then settles at a new, lower equilibrium.",
    params = list(recruit = 1, exhaustion_limit = 2, therapy = TRUE, therapy_start = 200,
                  therapy_kill_boost = 1.2, therapy_exh_mult = 2)
  )
)

# Controls shown in the page: id = name in default_params.
# restart = TRUE: changing it re-initialises the model; FALSE: applied live.
controls <- list(
  list(group = "Setup (restarts the simulation)", id = "dims",     label = "Grid size (n x n)",      min = 10, max = 60,  step = 1,  restart = TRUE),
  list(group = "Setup (restarts the simulation)", id = "n_tumour", label = "Initial tumour cells",   min = 0,  max = 400, step = 10, restart = TRUE),
  list(group = "Setup (restarts the simulation)", id = "n_tcell",  label = "Initial T cells",        min = 0,  max = 200, step = 5,  restart = TRUE),
  list(group = "Setup (restarts the simulation)", id = "seed",     label = "Random seed",            min = 1,  max = 999, step = 1,  restart = TRUE, type = "number"),
  list(group = "Tumour and nutrient", id = "resupply_time",   label = "Nutrient resupply time",      min = 1, max = 50,  step = 1),
  list(group = "Tumour and nutrient", id = "de_tumour",       label = "Tumour energy from nutrient", min = 1, max = 40,  step = 1),
  list(group = "Tumour and nutrient", id = "tumour_div",      label = "Tumour division prob.",       min = 0, max = 0.3, step = 0.01),
  list(group = "Tumour and nutrient", id = "tumour_motility", label = "Tumour motility",             min = 0, max = 0.5, step = 0.01),
  list(group = "T cells", id = "recruit",          label = "Recruitment (per 100 tumour cells)", min = 0, max = 15, step = 0.5),
  list(group = "T cells", id = "p_kill",           label = "Kill probability",                   min = 0, max = 1,  step = 0.05),
  list(group = "T cells", id = "de_tcell",         label = "T-cell energy per kill",             min = 1, max = 40, step = 1),
  list(group = "T cells", id = "tcell_prolif",     label = "Proliferation prob. after kill",     min = 0, max = 1,  step = 0.05),
  list(group = "T cells", id = "exhaustion_limit", label = "Exhaustion limit (kills)",           min = 1, max = 20, step = 1),
  list(group = "T cells", id = "chemotaxis",       label = "Chemotaxis toward tumour",           min = 0, max = 1,  step = 0.05),
  list(group = "Immunotherapy", id = "therapy",            label = "Checkpoint inhibitor (anti-PD-1)", type = "check"),
  list(group = "Immunotherapy", id = "therapy_start",      label = "Start at step",                    min = 0, max = 1000, step = 10),
  list(group = "Immunotherapy", id = "therapy_kill_boost", label = "Kill-probability boost (x)",       min = 1, max = 3,    step = 0.1),
  list(group = "Immunotherapy", id = "therapy_exh_mult",   label = "Exhaustion-limit multiplier (x)",  min = 1, max = 6,    step = 0.5)
)

# ---- Model code: runs natively here AND inside webR in the browser ----------
model_code <- r"---(
# ---- Model ------------------------------------------------------------------
TUMOUR <- 1L
TCELL  <- 2L
DX <- c(-1L, 0L, 1L, -1L, 1L, -1L, 0L, 1L)
DY <- c(-1L, -1L, -1L, 0L, 0L, 1L, 1L, 1L)

default_params <- list(
  dims = 40, n_tumour = 60, n_tcell = 10,
  resupply_time = 12, de_tumour = 14, tumour_div = 0.06, tumour_motility = 0.05,
  de_tcell = 12, p_kill = 0.5, tcell_prolif = 0.4, exhaustion_limit = 6,
  recruit = 1.0, chemotaxis = 0.6,
  therapy = FALSE, therapy_start = 200, therapy_kill_boost = 1.6,
  therapy_exh_mult = 4, seed = 1
)

initialize_model <- function(p) {
  set.seed(p$seed)
  m <- new.env()
  W <- H <- as.integer(p$dims)
  m$W <- W; m$H <- H; m$p <- p

  # Tumour: a compact cluster of distinct cells around the centre
  cx <- (W + 1) / 2; cy <- (H + 1) / 2
  cand <- expand.grid(x = seq_len(W), y = seq_len(H))
  d <- sqrt((cand$x - cx)^2 + (cand$y - cy)^2)
  cand <- cand[order(d + runif(nrow(cand), 0, 0.5)), ]
  nt <- min(p$n_tumour, W * H)
  tx <- cand$x[seq_len(nt)]; ty <- cand$y[seq_len(nt)]

  # T cells start scattered across the tissue
  ncel <- p$n_tcell
  m$type   <- c(rep(TUMOUR, nt), rep(TCELL, ncel))
  m$x      <- c(tx, sample.int(W, ncel, replace = TRUE))
  m$y      <- c(ty, sample.int(H, ncel, replace = TRUE))
  m$energy <- as.numeric(c(sample.int(2 * p$de_tumour, nt, replace = TRUE) - 1,
                           sample.int(2 * p$de_tcell, ncel, replace = TRUE) - 1))
  m$kills  <- integer(nt + ncel)
  m$alive  <- rep(TRUE, nt + ncel)

  # At most one tumour cell per grid site: id of the tumour cell there, 0 = none
  m$tum <- matrix(0L, W, H)
  m$tum[cbind(tx, ty)] <- seq_len(nt)

  # Nutrient field (the "grass"): available, or resupplying with a countdown
  m$fully     <- matrix(sample(c(TRUE, FALSE), W * H, replace = TRUE), W, H)
  m$countdown <- matrix(ifelse(m$fully, p$resupply_time,
                               sample.int(p$resupply_time, W * H, replace = TRUE) - 1L),
                        W, H)

  m$step <- 0L
  m$kill_events <- 0L
  record(m)
  m
}

therapy_on <- function(m) m$p$therapy && m$step >= m$p$therapy_start
exh_limit  <- function(m) m$p$exhaustion_limit * (if (therapy_on(m)) m$p$therapy_exh_mult else 1)
kill_prob  <- function(m) min(1, m$p$p_kill * (if (therapy_on(m)) m$p$therapy_kill_boost else 1))

add_agent <- function(m, type, x, y, energy, kills = 0L) {
  m$type   <- c(m$type, type)
  m$x      <- c(m$x, x)
  m$y      <- c(m$y, y)
  m$energy <- c(m$energy, energy)
  m$kills  <- c(m$kills, kills)
  m$alive  <- c(m$alive, TRUE)
  id <- length(m$alive)
  if (type == TUMOUR) m$tum[x, y] <- id
  id
}

remove_agent <- function(m, i) {
  m$alive[i] <- FALSE
  if (m$type[i] == TUMOUR) m$tum[m$x[i], m$y[i]] <- 0L
}

neighbours <- function(m, i) {
  list(x = ((m$x[i] - 1L + DX) %% m$W) + 1L,
       y = ((m$y[i] - 1L + DY) %% m$H) + 1L)
}

tumour_step <- function(m, i) {
  p <- m$p
  nb <- neighbours(m, i)
  free <- m$tum[cbind(nb$x, nb$y)] == 0L

  # Occasional migration into a free neighbouring site
  if (any(free) && runif(1) < p$tumour_motility) {
    k <- which(free); k <- k[sample.int(length(k), 1)]
    m$tum[m$x[i], m$y[i]] <- 0L
    m$x[i] <- nb$x[k]; m$y[i] <- nb$y[k]
    m$tum[m$x[i], m$y[i]] <- i
    nb <- neighbours(m, i)
    free <- m$tum[cbind(nb$x, nb$y)] == 0L
  }

  # Metabolism costs 1 unit; starved cells die (necrosis)
  m$energy[i] <- m$energy[i] - 1
  if (m$energy[i] < 0) { remove_agent(m, i); return(invisible()) }

  # Take up nutrient at this site
  if (m$fully[m$x[i], m$y[i]]) {
    m$energy[i] <- m$energy[i] + p$de_tumour
    m$fully[m$x[i], m$y[i]] <- FALSE
  }

  # Divide into a free neighbouring site (contact inhibition: no room, no division)
  if (any(free) && runif(1) <= p$tumour_div) {
    k <- which(free); k <- k[sample.int(length(k), 1)]
    m$energy[i] <- m$energy[i] / 2
    add_agent(m, TUMOUR, nb$x[k], nb$y[k], m$energy[i])
  }
}

tcell_step <- function(m, i) {
  p <- m$p
  nb <- neighbours(m, i)

  # Move: with prob `chemotaxis` head for a neighbouring tumour cell if one exists
  tgt <- which(m$tum[cbind(nb$x, nb$y)] > 0L)
  k <- if (length(tgt) > 0 && runif(1) < p$chemotaxis) {
    tgt[sample.int(length(tgt), 1)]
  } else sample.int(8L, 1)
  m$x[i] <- nb$x[k]; m$y[i] <- nb$y[k]

  # Lifespan: lose 1 unit per step; die when it runs out
  m$energy[i] <- m$energy[i] - 1
  if (m$energy[i] < 0) { remove_agent(m, i); return(invisible()) }

  # Exhausted T cells (too many kills) can no longer kill or proliferate
  if (m$kills[i] >= exh_limit(m)) return(invisible())

  target <- m$tum[m$x[i], m$y[i]]
  if (target > 0L && runif(1) <= kill_prob(m)) {
    remove_agent(m, target)
    m$kill_events <- m$kill_events + 1L
    m$energy[i] <- m$energy[i] + p$de_tcell
    m$kills[i] <- m$kills[i] + 1L
    # Antigen-driven clonal expansion
    if (runif(1) <= p$tcell_prolif) {
      m$energy[i] <- m$energy[i] / 2
      add_agent(m, TCELL, m$x[i], m$y[i], m$energy[i], m$kills[i])
    }
  }
}

nutrient_step <- function(m) {
  R <- m$p$resupply_time
  growing <- !m$fully
  ready   <- growing & m$countdown <= 0
  m$fully[ready]     <- TRUE
  m$countdown[ready] <- R
  dec <- growing & !ready
  m$countdown[dec] <- m$countdown[dec] - 1L
}

recruit_tcells <- function(m) {
  # Recruitment from the circulation, proportional to tumour burden (antigen load)
  n_tum <- sum(m$alive & m$type == TUMOUR)
  n_new <- rpois(1, m$p$recruit * n_tum / 100)
  for (j in seq_len(n_new)) {
    add_agent(m, TCELL, sample.int(m$W, 1), sample.int(m$H, 1),
              sample.int(2 * m$p$de_tcell, 1) - 1)
  }
}

counts <- function(m) {
  a <- m$alive
  tc <- a & m$type == TCELL
  exh <- tc & m$kills >= exh_limit(m)
  c(tumour = sum(a & m$type == TUMOUR), active = sum(tc & !exh),
    exhausted = sum(exh), nutrient = sum(m$fully))
}

record <- function(m) {
  cc <- counts(m)
  m$h_step      <- c(m$h_step, m$step)
  m$h_tumour    <- c(m$h_tumour, cc[["tumour"]])
  m$h_active    <- c(m$h_active, cc[["active"]])
  m$h_exhausted <- c(m$h_exhausted, cc[["exhausted"]])
  m$h_nutrient  <- c(m$h_nutrient, cc[["nutrient"]])
}

model_step <- function(m) {
  ids <- which(m$alive)
  ids <- ids[sample.int(length(ids))]
  for (i in ids) {
    if (!m$alive[i]) next
    if (m$type[i] == TUMOUR) tumour_step(m, i) else tcell_step(m, i)
  }
  nutrient_step(m)
  recruit_tcells(m)
  m$step <- m$step + 1L
  record(m)

  if (length(m$alive) > 4 * sum(m$alive) + 500) {
    keep <- m$alive
    old_ids <- which(keep)
    for (v in c("type", "x", "y", "energy", "kills", "alive")) m[[v]] <- m[[v]][keep]
    remap <- integer(length(keep)); remap[old_ids] <- seq_along(old_ids)
    m$tum[m$tum > 0L] <- remap[m$tum[m$tum > 0L]]
  }
}

# ---- Bridge to the web page ---------------------------------------------------
# Advance the model n steps and return everything the page needs as ONE numeric
# vector (fast to transfer from webR). `from` = history rows the page already has.
run_and_pack <- function(m, n, from) {
  for (k in seq_len(n)) model_step(m)
  nh  <- length(m$h_step) - from
  idx <- if (nh > 0) seq.int(from + 1, length.out = nh) else integer(0)
  lim <- exh_limit(m)
  tu <- which(m$alive & m$type == TUMOUR)
  tc <- which(m$alive & m$type == TCELL)
  ex <- tc[m$kills[tc] >= lim]
  ac <- tc[m$kills[tc] < lim]
  level <- ifelse(m$fully, 1, 1 - m$countdown / m$p$resupply_time)
  c(m$step, m$W, m$H, as.numeric(therapy_on(m)), lim,
    length(idx), m$h_step[idx], m$h_tumour[idx], m$h_active[idx],
    m$h_exhausted[idx], m$h_nutrient[idx],
    length(tu), m$x[tu], m$y[tu], round(m$energy[tu], 1),
    length(ac), m$x[ac], m$y[ac], round(m$energy[ac], 1), m$kills[ac],
    length(ex), m$x[ex], m$y[ex], round(m$energy[ex], 1), m$kills[ex],
    round(as.vector(level), 2))          # site (x, y) at index (y - 1) * W + x
}
)---"

# Load the model here too, and check it runs before writing the page
eval(parse(text = model_code))
local({
  m <- initialize_model(default_params)
  v <- run_and_pack(m, 5, 0)
  stopifnot(is.numeric(v), m$step == 5)
})

# ---- Page template ------------------------------------------------------------
page_template <- r"---(<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8"/>
<meta name="viewport" content="width=device-width, initial-scale=1"/>
<title>T cells vs. tumour</title>
<style>
:root { --bg:#ffffff; --fg:#1d1d1f; --muted:#5f6368; --line:#e3e3e3; --panel:#f7f7f8;
        --accent:#1F77B4; --warn:#b3261e; }
* { box-sizing: border-box; }
body { margin:0; background:var(--bg); color:var(--fg);
       font-family: system-ui, -apple-system, 'Segoe UI', Roboto, sans-serif; line-height:1.45; }
.wrap { max-width:1400px; margin:0 auto; padding:20px 16px 40px; }
h1 { font-size:1.5rem; margin:0 0 4px; }
.sub { color:var(--muted); margin:0 0 16px; max-width:1000px; }
.layout { display:grid; grid-template-columns: 300px minmax(0, 1fr); gap:20px; align-items:start; }
@media (max-width: 900px) { .layout { grid-template-columns: 1fr; } main { order: -1; } .plot { height: 440px; } }
aside { background:var(--panel); border:1px solid var(--line); border-radius:10px; padding:12px 14px; }
aside h3 { font-size:0.8rem; text-transform:uppercase; letter-spacing:0.04em; color:var(--muted);
           margin:14px 0 6px; }
aside h3:first-child { margin-top:0; }
.ctl { margin:6px 0 10px; }
.ctl label { display:flex; justify-content:space-between; font-size:0.88rem; gap:8px; }
.ctl label span.v { font-variant-numeric: tabular-nums; font-weight:600; }
.ctl input[type=range] { width:100%; margin:2px 0 0; }
.ctl input[type=number] { width:90px; padding:2px 6px; }
.ctl.check label { justify-content:flex-start; align-items:center; gap:8px; }
select { width:100%; font-size:0.95rem; padding:6px 8px; border-radius:6px; border:1px solid #bbb; background:#fff; }
.desc { font-size:0.85rem; color:var(--muted); margin:6px 0 0; }
.toolbar { display:flex; flex-wrap:wrap; gap:8px; align-items:center; margin-bottom:8px; }
button { font-size:0.92rem; padding:7px 14px; border-radius:6px; border:1px solid #bbb;
         background:#fff; cursor:pointer; }
button.primary { background:var(--accent); border-color:var(--accent); color:#fff; }
button:disabled { opacity:0.45; cursor:default; }
.toolbar label { font-size:0.85rem; color:var(--muted); display:flex; align-items:center; gap:6px; }
.toolbar input[type=number] { width:70px; padding:4px 6px; }
.toolbar input[type=range] { width:110px; }
.status { font-size:0.9rem; padding:6px 10px; border-radius:6px; background:var(--panel);
          border:1px solid var(--line); margin-bottom:8px; font-variant-numeric: tabular-nums; }
.status.err { color:var(--warn); border-color:var(--warn); }
.log { font-size:0.8rem; color:var(--muted); min-height:1.2em; margin:-2px 0 8px; }
.plots { display:grid; grid-template-columns: minmax(0,1fr) minmax(0,1fr); gap:12px; }
@media (max-width: 1100px) { .plots { grid-template-columns: 1fr; } }
.plot { height:540px; border:1px solid var(--line); border-radius:10px; }
details { border-top:1px solid var(--line); padding:12px 0; margin-top:16px; }
summary { cursor:pointer; font-weight:600; }
.note { font-size:0.82rem; color:var(--muted); }
</style>
<script>__PLOTLY_JS__</script>
</head>
<body>
<div class="wrap">
  <h1>T cells vs. tumour: an agent-based immune-oncology model</h1>
  <p class="sub">Purple circles are tumour cells, blue triangles active cytotoxic T cells, grey triangles
  exhausted T cells; the background shows nutrient supply (light = available, dark = depleted).
  The model runs in R inside your browser (webR). Setup controls restart the simulation;
  all other parameters apply immediately, even while it is running.</p>

  <div class="layout">
    <aside>
      <h3>Scenario</h3>
      <select id="preset"></select>
      <p class="desc" id="preset_desc"></p>
      <div id="controls"></div>
    </aside>

    <main>
      <div class="toolbar">
        <button id="b_play" class="primary" disabled>Play</button>
        <button id="b_step" disabled>Step</button>
        <button id="b_run" disabled>Run</button>
        <label><input type="number" id="n_run" value="200" min="1" step="50"> steps</label>
        <button id="b_reset" disabled>Reset</button>
        <label>Speed <input type="range" id="speed" min="0" max="500" step="25" value="400"></label>
        <label>Steps per frame <input type="number" id="spf" value="1" min="1" max="50"></label>
      </div>
      <div class="status" id="status">Starting R in your browser (webR)&hellip; the first load can take 10&ndash;30 seconds.</div>
      <div class="log" id="log"></div>
      <div class="plots">
        <div class="plot" id="grid"></div>
        <div class="plot" id="ts"></div>
      </div>

      <details>
        <summary>Model rules</summary>
        <p>Each step, every agent acts once in random order.</p>
        <h4>Tumour cells (at most one per grid site)</h4>
        <ol>
          <li>With probability <i>motility</i>, migrate to a free neighbouring site.</li>
          <li>Lose 1 energy unit (metabolism); if energy &lt; 0 the cell dies (necrosis).</li>
          <li>If the site has nutrient, take it up and gain <i>energy from nutrient</i>.</li>
          <li>With probability <i>division</i>, divide into a free neighbouring site; the parent's energy is
          split between the two cells. No free neighbour means no division (contact inhibition).</li>
        </ol>
        <h4>T cells</h4>
        <ol>
          <li>Move to a neighbouring site. With probability <i>chemotaxis</i>, choose a site that holds a tumour
          cell if there is one; otherwise move at random.</li>
          <li>Lose 1 energy unit; if energy &lt; 0 the T cell dies (finite lifespan).</li>
          <li>If not exhausted and sharing a site with a tumour cell, kill it with probability
          <i>kill probability</i>, gain <i>energy per kill</i> and record the kill.</li>
          <li>After a kill, with probability <i>proliferation</i>, divide (clonal expansion); energy is split.</li>
          <li>A T cell whose kill count reaches the <i>exhaustion limit</i> is exhausted: it can no longer kill
          or divide, and lives out its remaining lifespan.</li>
        </ol>
        <p><b>Recruitment.</b> Each step, new T cells arrive at random sites; the number is Poisson with mean
        <i>recruitment</i> &times; (tumour cells / 100).</p>
        <p><b>Nutrient.</b> A consumed site is resupplied after <i>resupply time</i> steps.</p>
        <p><b>Checkpoint inhibitor (anti-PD-1).</b> From the start step onward, the kill probability is
        multiplied by the <i>kill boost</i> and the exhaustion limit by the <i>exhaustion multiplier</i>,
        which reinvigorates exhausted T cells whose kill count is now below the limit.</p>
        <p><i>A teaching model: the rules are stylised and the parameters are not calibrated to data.</i></p>
      </details>
      <p class="note">__FOOTER__</p>
    </main>
  </div>
</div>

<script type="module">
import { WebR } from "__WEBR_URL__";

const MODEL_CODE = __MODEL_CODE__;
const PRESETS    = __PRESETS__;
const CONTROLS   = __CONTROLS__;
const DEFAULTS   = __DEFAULTS__;
const WEBR_OPTS  = __WEBR_OPTS__;

const COL = { tumour: '#8E2C83', active: '#1F77B4', exhausted: '#8C8C8C',
              nutrient: '#C9A227', therapy: '#2CA02C' };
const $ = (id) => document.getElementById(id);
const sleep = (ms) => new Promise((r) => setTimeout(r, ms));

const S = { webR: null, ready: false, running: false, queue: Promise.resolve(),
            hist: null, last: null, p: null, stopRequested: false, loopId: 0, resets: 0 };

// ---------------- controls ----------------
function fmt(v, step) {
  if (typeof v === 'boolean') return v ? 'on' : 'off';
  const d = String(step).includes('.') ? String(step).split('.')[1].length : 0;
  return Number(v).toFixed(d);
}
function buildControls() {
  const box = $('controls');
  let group = null;
  for (const c of CONTROLS) {
    if (c.group !== group) {
      group = c.group;
      const h = document.createElement('h3'); h.textContent = group; box.appendChild(h);
    }
    const div = document.createElement('div');
    div.className = 'ctl' + (c.type === 'check' ? ' check' : '');
    const id = 'in_' + c.id;
    if (c.type === 'check') {
      div.innerHTML = `<label><input type="checkbox" id="${id}"> ${c.label}</label>`;
    } else if (c.type === 'number') {
      div.innerHTML = `<label>${c.label} <input type="number" id="${id}" min="${c.min}" max="${c.max}" step="${c.step}"></label>`;
    } else {
      div.innerHTML = `<label>${c.label} <span class="v" id="v_${c.id}"></span></label>` +
        `<input type="range" id="${id}" min="${c.min}" max="${c.max}" step="${c.step}">`;
    }
    box.appendChild(div);
    const el = $(id);
    el.addEventListener('input', () => showValue(c));
    el.addEventListener('change', () => onControlChange(c));
  }
}
function showValue(c) {
  const v = $('v_' + c.id);
  if (v) v.textContent = fmt(Number($('in_' + c.id).value), c.step);
}
function setControls(params) {
  for (const c of CONTROLS) {
    const el = $('in_' + c.id);
    if (c.type === 'check') el.checked = !!params[c.id];
    else el.value = params[c.id];
    showValue(c);
  }
}
function readParams() {
  const p = { ...DEFAULTS };
  for (const c of CONTROLS) {
    const el = $('in_' + c.id);
    p[c.id] = c.type === 'check' ? el.checked : Number(el.value);
  }
  return p;
}
function rList(obj) {
  const parts = Object.entries(obj).map(([k, v]) => {
    if (typeof v === 'boolean') return `${k} = ${v ? 'TRUE' : 'FALSE'}`;
    const x = Number(v);
    if (!Number.isFinite(x)) throw new Error('Invalid value for ' + k);
    return `${k} = ${x}`;
  });
  return 'list(' + parts.join(', ') + ')';
}

// ---------------- R calls (serialised) ----------------
function withR(fn) {
  const run = S.queue.then(fn);
  S.queue = run.catch(() => {});
  return run;
}
function ingest(v) {
  let i = 0;
  const take = (n) => { const out = Array.from(v.slice(i, i + n)); i += n; return out; };
  const step = v[i++], W = v[i++], H = v[i++], therapyOn = v[i++] === 1, lim = v[i++];
  const nh = v[i++];
  const h = S.hist;
  h.t.push(...take(nh)); h.tum.push(...take(nh)); h.act.push(...take(nh));
  h.exh.push(...take(nh)); h.nut.push(...take(nh));
  const nt = v[i++]; const tx = take(nt), ty = take(nt), te = take(nt);
  const na = v[i++]; const ax = take(na), ay = take(na), ae = take(na), ak = take(na);
  const ne = v[i++]; const ex = take(ne), ey = take(ne), ee = take(ne), ek = take(ne);
  const flat = take(W * H);
  S.last = { step, W, H, therapyOn, lim, tx, ty, te, ax, ay, ae, ak, ex, ey, ee, ek, flat };
}
async function resetModel() {
  S.stopRequested = true;
  await withR(async () => {
    const p = readParams();
    S.p = p;
    await S.webR.evalRVoid(`m <- initialize_model(modifyList(default_params, ${rList(p)}))`);
    S.hist = { t: [], tum: [], act: [], exh: [], nut: [] };
    S.resets += 1;
    ingest(await S.webR.evalRRaw('run_and_pack(m, 0L, 0L)', 'number[]'));
  });
  draw();
  log('Model reset with the current parameters.');
}
async function advance(n) {
  await withR(async () => {
    ingest(await S.webR.evalRRaw(`run_and_pack(m, ${n}L, ${S.hist.t.length}L)`, 'number[]'));
  });
}
async function applyLive(c) {
  const p = readParams();
  const live = {};
  for (const k of CONTROLS) if (!k.restart) live[k.id] = p[k.id];
  S.p = { ...S.p, ...live };
  await withR(() => S.webR.evalRVoid(`m$p <- modifyList(m$p, ${rList(live)})`));
  draw();
  const val = c.type === 'check' ? (p[c.id] ? 'on' : 'off') : fmt(p[c.id], c.step);
  log(`${c.label} set to ${val} at step ${S.last ? S.last.step : 0}.`);
}
async function onControlChange(c) {
  if (!S.ready) return;
  try {
    if (c.restart) { await resetModel(); } else { await applyLive(c); }
  } catch (e) { fail(e); }
}

// ---------------- plotting ----------------
function jitter(n) { return Array.from({ length: n }, () => 0.2 * Math.random()); }
function gridFigure() {
  const L = S.last;
  const z = [];
  for (let y = 0; y < L.H; y++) z.push(L.flat.slice(y * L.W, (y + 1) * L.W));
  const seq = (n) => Array.from({ length: n }, (_, k) => k + 1);
  const ja = jitter(L.ax.length), je = jitter(L.ex.length);
  const data = [
    { type: 'heatmap', x: seq(L.W), y: seq(L.H), z, zmin: 0, zmax: 1, showscale: false,
      colorscale: [[0, '#5A3A2E'], [1, '#F3DCD4']], name: 'Nutrient',
      hovertemplate: 'site (%{x}, %{y})<br>nutrient: %{z:.0%}<extra></extra>' },
    { type: 'scatter', mode: 'markers', name: 'Tumour cells', x: L.tx, y: L.ty,
      text: L.te.map((e) => `Tumour cell<br>energy ${e}`), hoverinfo: 'text',
      marker: { symbol: 'circle', size: 7, color: COL.tumour, line: { color: 'white', width: 0.6 } } },
    { type: 'scatter', mode: 'markers', name: 'Active T cells',
      x: L.ax.map((v) => v + 0.2), y: L.ay.map((v, k) => v + ja[k]),
      text: L.ae.map((e, k) => `Active T cell<br>energy ${e}<br>kills ${L.ak[k]}`), hoverinfo: 'text',
      marker: { symbol: 'triangle-up', size: 9, color: COL.active, line: { color: 'white', width: 0.7 } } },
    { type: 'scatter', mode: 'markers', name: 'Exhausted T cells',
      x: L.ex.map((v) => v + 0.2), y: L.ey.map((v, k) => v + je[k]),
      text: L.ee.map((e, k) => `Exhausted T cell<br>energy ${e}<br>kills ${L.ek[k]}`), hoverinfo: 'text',
      marker: { symbol: 'triangle-up', size: 9, color: COL.exhausted, line: { color: 'white', width: 0.7 } } }
  ];
  const layout = {
    margin: { t: 10, l: 35, r: 10, b: 30 }, uirevision: 'grid', showlegend: true,
    datarevision: S.resets + ':' + L.step,
    legend: { orientation: 'h', x: 0, y: -0.06, yanchor: 'top' },
    xaxis: { range: [0.5, L.W + 0.5], showgrid: false, zeroline: false, constrain: 'domain' },
    yaxis: { range: [0.5, L.H + 0.5], showgrid: false, zeroline: false, scaleanchor: 'x', constrain: 'domain' }
  };
  return { data, layout };
}
function tsFigure() {
  const h = S.hist, L = S.last, p = S.p;
  const t = L.step;
  const xmax = Math.max(20, Math.ceil(t * 1.05));   // the time axis grows with the simulation
  const shapes = [], annotations = [];
  if (p.therapy && t >= p.therapy_start) {
    shapes.push({ type: 'line', xref: 'x', yref: 'paper', x0: p.therapy_start, x1: p.therapy_start,
                  y0: 0, y1: 1, line: { color: COL.therapy, dash: 'dot', width: 2 } });
    annotations.push({ xref: 'x', yref: 'paper', x: p.therapy_start, y: 1, text: 'checkpoint inhibitor',
                       showarrow: false, xanchor: 'left', yanchor: 'top', font: { color: COL.therapy, size: 11 } });
  }
  const line = (name, y, color, extra = {}) =>
    ({ type: 'scatter', mode: 'lines', name, x: h.t, y, line: { color, width: 2, ...(extra.line || {}) }, ...extra.rest });
  const data = [
    line('Tumour cells', h.tum, COL.tumour, { line: { width: 2.5 } }),
    line('Active T cells', h.act, COL.active),
    line('Exhausted T cells', h.exh, COL.exhausted, { line: { dash: 'dash' } }),
    line('Nutrient-available sites', h.nut, COL.nutrient, { line: { width: 1.5 }, rest: { yaxis: 'y2', visible: 'legendonly' } })
  ];
  const layout = {
    margin: { t: 10, l: 50, r: 55, b: 40 }, uirevision: 'ts', hovermode: 'x unified',
    datarevision: S.resets + ':' + t,   // history arrays grow in place, so tell plotly they changed
    legend: { orientation: 'h', x: 0, y: -0.14, yanchor: 'top' },
    xaxis: { title: { text: 'Step' }, range: [0, xmax], zeroline: false },
    yaxis: { title: { text: 'Number of cells' }, rangemode: 'tozero', zeroline: false },
    yaxis2: { overlaying: 'y', side: 'right', range: [0, L.W * L.H], showgrid: false, zeroline: false,
              title: { text: 'Nutrient sites', font: { color: COL.nutrient } }, tickfont: { color: COL.nutrient } },
    shapes, annotations
  };
  return { data, layout };
}
const PCONF = { displaylogo: false, responsive: true };
function draw() {
  if (!S.last) return;
  const g = gridFigure(), s = tsFigure();
  Plotly.react('grid', g.data, g.layout, PCONF);
  Plotly.react('ts', s.data, s.layout, PCONF);
  const L = S.last, ther = S.p.therapy ? (L.therapyOn ? ' | therapy ON' : ` | therapy from step ${S.p.therapy_start}`) : '';
  setStatus(`Step ${L.step} | tumour cells: ${L.tx.length} | T cells: ${L.ax.length + L.ex.length} ` +
            `(${L.ex.length} exhausted)${ther}${S.running ? ' | running' : ''}`);
}
function setStatus(txt, err = false) { const s = $('status'); s.textContent = txt; s.classList.toggle('err', err); }
function log(txt) { $('log').textContent = txt; }
function fail(e) { console.error(e); S.running = false; updateButtons(); setStatus('Error: ' + (e && e.message ? e.message : e), true); }

// ---------------- run controls ----------------
function updateButtons() {
  const on = S.ready;
  $('b_play').disabled = !on; $('b_step').disabled = !on || S.running;
  $('b_run').disabled = !on || S.running; $('b_reset').disabled = !on;
  $('b_play').textContent = S.running ? 'Pause' : 'Play';
}
function delayMs() { return 500 - Number($('speed').value); }
function spf() { return Math.max(1, Math.min(50, Math.round(Number($('spf').value) || 1))); }

async function play() {
  if (S.running) { S.running = false; updateButtons(); draw(); return; }
  S.running = true; S.stopRequested = false; updateButtons();
  const my = ++S.loopId;
  try {
    while (S.running && !S.stopRequested && S.loopId === my) {
      const t0 = performance.now();
      await advance(spf());
      draw();
      await sleep(Math.max(0, delayMs() - (performance.now() - t0)));
    }
  } catch (e) { fail(e); }
  if (S.loopId === my) { S.running = false; updateButtons(); draw(); }
}
async function runN() {
  let left = Math.max(1, Math.round(Number($('n_run').value) || 1));
  S.running = true; S.stopRequested = false; updateButtons();
  const my = ++S.loopId;
  try {
    while (left > 0 && !S.stopRequested && S.running && S.loopId === my) {
      const k = Math.min(10, left);
      await advance(k); left -= k; draw();
      await sleep(0);
    }
  } catch (e) { fail(e); }
  if (S.loopId === my) { S.running = false; updateButtons(); draw(); }
}

// ---------------- start-up ----------------
function buildPresets() {
  const sel = $('preset');
  PRESETS.forEach((pr, k) => { const o = document.createElement('option'); o.value = k; o.textContent = pr.name; sel.appendChild(o); });
  const apply = () => {
    const pr = PRESETS[Number(sel.value)];
    $('preset_desc').textContent = pr.desc;
    setControls({ ...DEFAULTS, ...pr.params });
  };
  sel.addEventListener('change', async () => {
    apply();
    if (S.ready) { try { await resetModel(); log('Scenario loaded: ' + PRESETS[Number(sel.value)].name + '.'); } catch (e) { fail(e); } }
  });
  apply();
}

async function main() {
  buildControls();
  buildPresets();
  $('b_play').addEventListener('click', play);
  $('b_step').addEventListener('click', async () => { try { await advance(1); draw(); } catch (e) { fail(e); } });
  $('b_run').addEventListener('click', runN);
  $('b_reset').addEventListener('click', async () => { S.running = false; try { await resetModel(); } catch (e) { fail(e); } updateButtons(); });
  try {
    S.webR = new WebR(WEBR_OPTS);
    await S.webR.init();
    await S.webR.evalRVoid(MODEL_CODE);
    S.ready = true;
    await resetModel();
    updateButtons();
    log('Ready. Press Play.');
  } catch (e) { fail(e); }
}
main();
</script>
</body>
</html>
)---"

# ---- Fill the template and write the page ---------------------------------------
fill <- function(tpl, key, value) {
  i <- regexpr(key, tpl, fixed = TRUE)
  if (i < 0) stop("placeholder not found: ", key)
  paste0(substr(tpl, 1, i - 1), value, substr(tpl, i + nchar(key), nchar(tpl)))
}
js_json <- function(x) {
  s <- as.character(toJSON(x, auto_unbox = TRUE, null = "null", digits = NA))
  gsub("</", "<\\/", s, fixed = TRUE)
}

plotly_js_file <- system.file("htmlwidgets", "lib", "plotlyjs", "plotly-latest.min.js", package = "plotly")
if (!nzchar(plotly_js_file)) stop("Could not find plotly.js: please install the 'plotly' R package.")
plotly_js <- paste(readLines(plotly_js_file, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
plotly_js <- gsub("</script", "<\\/script", plotly_js, ignore.case = TRUE)

presets_json <- unname(lapply(names(scenarios), function(nm)
  list(name = nm, desc = scenarios[[nm]]$desc, params = setNames(scenarios[[nm]]$params, names(scenarios[[nm]]$params)))))
for (k in seq_along(presets_json)) if (length(presets_json[[k]]$params) == 0) presets_json[[k]]$params <- structure(list(), names = character(0))

controls_json <- lapply(controls, function(c) {
  if (is.null(c$restart)) c$restart <- FALSE
  if (is.null(c$type)) c$type <- "range"
  c
})

webr_url <- sprintf("https://webr.r-wasm.org/%s/webr.mjs", webr_version)

html <- page_template
html <- fill(html, "__WEBR_URL__", webr_url)
html <- fill(html, "__MODEL_CODE__", js_json(model_code))
html <- fill(html, "__PRESETS__", js_json(presets_json))
html <- fill(html, "__CONTROLS__", js_json(controls_json))
html <- fill(html, "__DEFAULTS__", js_json(default_params))
html <- fill(html, "__WEBR_OPTS__", "{}")
html <- fill(html, "__FOOTER__", sprintf(
  "Generated in R on %s. Runs R %s in the browser via webR %s; plots by plotly.js. Adapted from the Agents.jl predator-prey example.",
  format(Sys.Date()), "(WebAssembly)", webr_version))
html <- fill(html, "__PLOTLY_JS__", plotly_js)   # last: it is large

writeLines(enc2utf8(html), out_file, useBytes = TRUE)
message(sprintf("Wrote %s (%.1f MB)", normalizePath(out_file), file.size(out_file) / 1e6))

if (open_after) {
  if (requireNamespace("servr", quietly = TRUE)) {
    message("Serving the folder locally with servr; open the page from the browser tab that appears.")
    servr::httd(dirname(normalizePath(out_file)))
  } else {
    message("Opening the file directly. If the page stays on 'Starting R', install 'servr' ",
            "and run servr::httd() in this folder, or host the file on GitHub Pages.")
    utils::browseURL(out_file)
  }
}
