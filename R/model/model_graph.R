# The fitted NIMBLE model

#Sintra capture histories and visual counts +
#the removal data (.rem) and the Spanish data (.sp).
Count_model <- nimbleCode({
  #These are the five reference capture logits. The fitted priors have mean -5 and SD 2.
  a.pm ~ dnorm(-5, sd = 2)
  a.pf ~ dnorm(-5, sd = 2)
  a.pb ~ dnorm(-5, sd = 2)
  a.ph ~ dnorm(-5, sd = 2)
  a.ph.sp ~ dnorm(-5, sd = 2)
  #recapture effects
  beta.m ~ dnorm(0, sd = 1) 
  beta.f ~ dnorm(0, sd = 1)
  beta.b ~ dnorm(0, sd = 1)
  beta.h ~ dnorm(0, sd = 1)
  #number of traps
  btr ~ T(dnorm(btr_prior_mean, sd = btr_prior_sd), 0,)
  #Area effect
  bAbait ~ dnorm(bA_prior_mean, sd = bA_prior_sd)
  bAbask ~ dnorm(bA_prior_mean, sd = bA_prior_sd)

  #convert the reference logits into daily probabilities before and after a capture.
  logit(pm) <- a.pm
  logit(pf) <- a.pf
  logit(pb) <- a.pb
  logit(ph) <- a.ph
  logit(ph.sp) <- a.ph.sp
  logit(pm.recp) <- a.pm + beta.m
  logit(pf.recp) <- a.pf + beta.f
  logit(pb.recp) <- a.pb + beta.b
  logit(ph.recp) <- a.ph + beta.h
  trapday_hazard_ratio <- pow(2, btr - 1)
  area_double_hazard_bait <- pow(2, bAbait)
  area_double_hazard_bask <- pow(2, bAbask)

  #The last day in the pond represents each turtle's presence over the Sintra visits.
  phi <- 0.999
  psi ~ dbeta(1, 1)
  #Reference Capture probabilities for first capture (per method) or recapture
  for (g in 1:n_cmr_groups) {
    q.m[g] <- (1 - group_recp.m[g]) * pm + group_recp.m[g] * pm.recp
    q.f[g] <- (1 - group_recp.f[g]) * pf + group_recp.f[g] * pf.recp
    q.b[g] <- (1 - group_recp.b[g]) * pb + group_recp.b[g] * pb.recp
    q.h[g] <- (1 - group_recp.h[g]) * ph + group_recp.h[g] * ph.recp
    #Capture probabilites scales per method specific area and number of traps
    for (d in 1:n_days_cjs) {
      pcapcat[g, ((d - 1) * 5 + 1):(d * 5)] <- cmr_capture_probabilities(
        q.m[g], q.f[g], q.b[g], q.h[g],
        min_on_cjs[d], fyke_on_cjs[d], bask_on_cjs[d],
        log_min_cjs[d], log_fyke_cjs[d], log_bask_cjs[d],
        log_area_cjs, bAbait, bAbask, btr)
    }
  }
  for (h in 1:n_cmr_profiles) {
    cmr_prob[h, 1:n_days_cjs, 1:5] <- cmr_profile_probabilities(
      pcapcat[1:n_cmr_groups, 1:(n_days_cjs * 5)],
      cmr_profile_groups[h, 1:n_days_cjs], n_days_cjs)
  }
  
  #Here we allocate the actual trapping probability per day per situation (first capture/ trap type)
  for (i in 1:M) {
    last_day[i] ~ dcmr_lastday(psi, phi, n_days_cjs)
    y_cat_cjs[i, 1:n_days_cjs] ~ dcmr_observation(last_day[i],
      cmr_prob[cmr_profile[i], 1:n_days_cjs, 1:5],
      sampled.cjs[1:n_days_cjs], n_days_cjs)
  }
  cmr_abundance[1:(n_visual + 1)] <- cmr_abundance_counts(
    last_day[1:M], visual_day[1:n_visual_storage], M, n_days_cjs, n_visual)
  N.cjs <- cmr_abundance[1]
  #With a uniform inclusion probability, each initial count up to the site limit has equal weight.
  cmr_prior_ok ~ dbern(step(capacity.cjs - N.cjs))

  #Here I estimate how many turtles were visible and how many each observer counted.
  alpha.visual ~ dnorm(0, sd = 1.5)
  beta.temp.visual ~ dnorm(0, sd = 1)
  sigma.visual ~ T(dnorm(0, sd = .5), 0,)
  logit(a.visual.ref) <- alpha.visual
  odds_ratio.temp.visual <- exp(beta.temp.visual)
  for (o in 1:n_visual_observer) p.visual[o] ~ dbeta(1, 1)
  for (v in 1:n_visual) {
    u.raw.visual[v] ~ dnorm(0, sd = 1)
    u.visual[v] <- sigma.visual * u.raw.visual[v]
    logit(a.visual[v]) <- alpha.visual + beta.temp.visual * temp.visual[v] + u.visual[v]
    N.visual[v] <- cmr_abundance[v + 1]
    N.free.visual[v] <- N.visual[v] - visual_held[v]
    V.visual[v] ~ dbin(a.visual[v], N.free.visual[v])
  }
  for (r in 1:n_visual_obs) visual_count[r] ~ dbin(
    p.visual[visual_observer[r]], V.visual[visual_survey[r]])

  #In the original removal sites, growth applies to turtles left after the previous catch.
  for (i in 1:nsite.rem) {
    N.rem[first_pop.rem[i]] ~ dflat_count(capacity.rem[i])
    lambda.rem[i] ~ dlnorm(growth_meanlog, sdlog = growth_sdlog)
  }
  if (ntrans.rem > 0) {
    for (t in 1:ntrans.rem) {
      releases.rem[t] ~ drelease_count(release_upper.rem[t], release_prob)
      growth_mean.rem[t] <- lambda.rem[trans_site.rem[t]] *
        (N.rem[trans_prev.rem[t]] - removed.rem[trans_prev.rem[t]])
      N.rem[trans_next.rem[t]] ~ dpois_plus_release(
        growth_mean.rem[t], releases.rem[t], capacity.rem[trans_site.rem[t]])
    }
  }

  #This accumulates daily effort up to each trap check.
  for (s in 1:nseason.rem) {
    packed.rem[s_prob_first.rem[s]:s_prob_last.rem[s]] <- capture_checks(
      s_D.rem[s], s_Q.rem[s],
      min_on.rem[s_day_first.rem[s]:s_day_last.rem[s]],
      fyke_on.rem[s_day_first.rem[s]:s_day_last.rem[s]],
      bask_on.rem[s_day_first.rem[s]:s_day_last.rem[s]],
      log_min.rem[s_day_first.rem[s]:s_day_last.rem[s]],
      log_fyke.rem[s_day_first.rem[s]:s_day_last.rem[s]],
      log_bask.rem[s_day_first.rem[s]:s_day_last.rem[s]],
      area.rem[s_site.rem[s]],
      hand.rem[s_day_first.rem[s]:s_day_last.rem[s]],
      checked.rem[s_day_first.rem[s]:s_day_last.rem[s]],
      pm, pf, pb, ph, bAbait, bAbask, btr)
    pcap_days.rem[s] <- packed.rem[s_prob_last.rem[s]]
    cell_prob.rem[s_cell_first.rem[s]:s_cell_last.rem[s]] <- season_cell_probabilities(
      packed.rem[s_prob_first.rem[s]:s_prob_last.rem[s]], s_Q.rem[s])
    #One NIMBLE likelihood for the season total, check dates and trap methods.
    y.rem[s_cell_first.rem[s]:s_cell_last.rem[s]] ~ dremoval_season(
      cell_prob.rem[s_cell_first.rem[s]:s_cell_last.rem[s]],
      pcap_days.rem[s], N.rem[s_pop.rem[s]])
  }

  #Spain uses the same population process and a separate hand-capture probability.
  for (i in 1:nsite.sp) {
    N.sp[first_pop.sp[i]] ~ dflat_count(capacity.sp[i])
    lambda.sp[i] ~ dlnorm(growth_meanlog, sdlog = growth_sdlog)
  }
  if (ntrans.sp > 0) {
    for (t in 1:ntrans.sp) {
      releases.sp[t] ~ drelease_count(release_upper.sp[t], release_prob)
      growth_mean.sp[t] <- lambda.sp[trans_site.sp[t]] *
        (N.sp[trans_prev.sp[t]] - removed.sp[trans_prev.sp[t]])
      N.sp[trans_next.sp[t]] ~ dpois_plus_release(
        growth_mean.sp[t], releases.sp[t], capacity.sp[trans_site.sp[t]])
    }
  }

  #Here the Spanish check records enter the same seasonal likelihood.
  for (s in 1:nseason.sp) {
    packed.sp[s_prob_first.sp[s]:s_prob_last.sp[s]] <- capture_checks(
      s_D.sp[s], s_Q.sp[s],
      min_on.sp[s_day_first.sp[s]:s_day_last.sp[s]],
      fyke_on.sp[s_day_first.sp[s]:s_day_last.sp[s]],
      bask_on.sp[s_day_first.sp[s]:s_day_last.sp[s]],
      log_min.sp[s_day_first.sp[s]:s_day_last.sp[s]],
      log_fyke.sp[s_day_first.sp[s]:s_day_last.sp[s]],
      log_bask.sp[s_day_first.sp[s]:s_day_last.sp[s]],
      area.sp[s_site.sp[s]],
      hand.sp[s_day_first.sp[s]:s_day_last.sp[s]],
      checked.sp[s_day_first.sp[s]:s_day_last.sp[s]],
      pm, pf, pb, ph.sp, bAbait, bAbask, btr)
    pcap_days.sp[s] <- packed.sp[s_prob_last.sp[s]]
    cell_prob.sp[s_cell_first.sp[s]:s_cell_last.sp[s]] <- season_cell_probabilities(
      packed.sp[s_prob_first.sp[s]:s_prob_last.sp[s]], s_Q.sp[s])
    y.sp[s_cell_first.sp[s]:s_cell_last.sp[s]] ~ dremoval_season(
      cell_prob.sp[s_cell_first.sp[s]:s_cell_last.sp[s]],
      pcap_days.sp[s], N.sp[s_pop.sp[s]])
  }
})
