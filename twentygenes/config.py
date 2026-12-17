"""Every tunable number in one place.

Tune these on the DEV split only, then report results on the TEST split.
"""
from dataclasses import dataclass


@dataclass
class Config:
    # --- Knowledge: how strongly a disease predicts a symptom ---
    default_freq: float = 0.6       # used when HPO gives no frequency for an annotation
    freq_shrink: float = 5.0        # count frequencies (1/1, 3/4) get this many pseudo-patients at
                                    # default_freq; small case reports otherwise make features obligatory.
                                    # Default since 2026-12-13 (top-3 +9.0 after 15 questions, 145 dev
                                    # patients). Build-time: rebuild data/knowledge.pkl after changing it
    backoff_beta: float = 0.5       # credit per step when only an ANCESTOR of the asked term is annotated
    backoff_max_steps: int = 3
    backoff_min_depth: int = 2      # never back off to very broad terms ("Abnormality of the nervous system")
    backoff_mode: str = "beta"      # "beta": credit beta^steps; "ratio": LIRICAL-style bg(term)/bg(ancestor), any depth
    ratio_min_depth: int = 1        # "ratio" mode: deepest-allowed broad ancestor (1 = organ-system level)
    backoff_for_no: bool = True     # False: a "no" counts only against diseases annotated with that term
                                    # (or a more specific one), not a broader parent (LIRICAL-style)
    leak: float = 0.01              # minimum chance a symptom shows up for a reason outside the hypothesis
    background_scale: float = 1.0   # leak for a term = max(leak, scale x its average frequency across diseases)
    use_age: bool = True            # age-aware "no" answers (turn off for the ablation)
    yes_age_floor: float = 0.2      # a "yes" before typical onset is still possible

    # --- Answer noise: answers are observations, not ground truth ---
    answer_false_negative: float = 0.15  # feature is there but the answer is "no" (missed, not examined, mild)
    answer_false_positive: float = 0.02  # feature is absent but the answer is "yes"

    # --- Prior over explanations ---
    p_unsolved: float = 0.25        # prior that none of the candidate genes is the cause
    p_two_causes: float = 0.10      # tuned on dev (was 0.05); ~4.9% of solved exomes have 2+ causes (Posey et al., NEJM 2017)
    inheritance_mismatch: float = 0.02  # prior multiplier when zygosity doesn't fit the inheritance mode
    top_k_for_pairs: int = 30       # leading genes; each is paired with every candidate unit
    max_pairs: int = 5000           # keep only the best-scoring pairs
    p_three_causes: float = 0.05    # tuned on dev (0.01 / 0.03 / 0.06 tried); real triple diagnoses are rarer,
                                    # but a higher value lets a third cause surface without hurting single-cause patients
    triple_seed_pairs: int = 100    # three-cause hypotheses grow from this many best pairs
    max_triples: int = 3000
    # recommended number of questions: fitted table in data/pacing.json (scripts/fit_pacing.py)

    # --- More disease knowledge and a second ranking system (2026-12-13, off by default) ---
    text_annotations: bool = False  # add symptoms named in Mondo disease definitions (twentygenes/textmine.py)
    text_freq: float = 0.4          # frequency given to a text-mined symptom
    sim_weight: float = 0.0         # >0: rank genes by log P(gene) + sim_weight x semantic similarity
                                    # (Resnik best match of the 'yes' symptoms to the gene's diseases)

    # --- Which diseases (twentygenes.rarity.apply_disease_options) ---
    gene_links: str = "mendelian"   # "all": also POLYGENIC / UNKNOWN gene links (+~2,700 diseases, some common)
    common_weight: float = 1.0      # prior weight of diseases Mondo doesn't tag rare (1 = no prevalence prior)
    orphanet_signs: bool = False    # copy Orphanet clinical signs (data/orphanet/en_product4.xml) onto the
                                    # OMIM entries for the same disease (Mondo exact matches)
    prevalence_weight: float = 0.0  # >0: prior x (prevalence / median prevalence)^weight, from Orphanet
                                    # en_product9_prev.xml; diseases without a figure get the median

    # --- Subtype pooling and extra indicators (2026-12-14, off by default; twentygenes/pooling.py,
    #     twentygenes/indicators.py) ---
    gene_pool: float = 0.0          # >0: an entry borrows lambda x the max frequency of its gene's OTHER entries
    gene_pool_max_terms: int = 0    # >0: only entries with fewer direct symptoms than this borrow
    group_pool: float = 0.0         # >0: the same, from entries sharing a small Mondo parent class
    group_pool_max_terms: int = 20  # group borrowing only for thin entries (0 = every entry)
    group_pool_max_children: int = 60  # Mondo classes with more direct children are too broad to borrow from
    ig_target: str = "units"        # "genes": a question's value is the information it gives about WHICH
                                    # GENE(S), not which disease entry (subtypes of one gene count as one)
    variant_class_weight: float = 0.0  # >0: weight a disease entry by how typical the patient's variant type
                                    # (loss-of-function / missense / other) is for it, learned from other
                                    # published patients: (P(type | disease) / P(type | background))^w
    variant_class_bg: str = "0.10,0.78,0.12"  # background share of lof,missense,other among rare variants
    variant_class_prior_n: float = 2.0  # pseudo-patients pulling a disease's type shares toward the
                                    # pathogenic-variant average
    matchmaker_known: float = 0.0   # >0: matched patients (same gene, other papers) also raise KNOWN
                                    # diseases' symptom probabilities, to at most this x their share
    organ_known: float = 0.0        # >0: KNOWN diseases get a floor for symptoms in organ systems the
                                    # gene's mouse knockout / tissue expression points to

    # --- Undescribed ("new") diseases ---
    p_new_disease: float = 0.25     # share of single-cause prior on a disease not yet in HPO (tuned on dev; was 0.15)
    expansion_factor: float = 0.2   # a known disease gene causing a NEW set of symptoms (vs. an unknown gene)
    new_disease_scale: float = 2.0  # generic new-disease profile = scale x background frequency
    organ_boost: float = 3.0        # mouse/tissue evidence says this organ system is affected
    organ_miss: float = 0.7         # ...and this one isn't
    matchmaker_pseudocount: float = 0.5  # lower = trust matched patients more (tuned on dev; was 2.0)
    gene_profile_weight: float = 0.0  # >0: a new disease in a KNOWN gene borrows this fraction of the gene's
                                    # known diseases' symptom probabilities (phenotypic expansion)
    constraint_known: bool = False  # also weight KNOWN-disease units by gene constraint (gnomAD LOEUF), as
                                    # LIRICAL's genotype score uses how often healthy people carry broken copies

    # --- Question selection ---
    candidate_questions: int = 300  # pre-filter size before exact information gain
    question_pool_units: int = 25   # questions come from the leading N explanations' symptoms
    p_unknown_answer: float = 0.3   # expected chance a question comes back "unknown"
    use_history: bool = False       # use medical history: onset age + past features from the chart
    demo_weight: float = 0.0        # >0: weight diseases by how typical the patient's sex / age / vital
                                    # status is for them (learned from other published patients)
    demo_parts: str = "sex,age,vital"
    cost_slack: float = 0.4         # ask the cheapest question whose gain is within this fraction of the best
                                    # (0 = most informative). 0.4: same top-1 at 15 questions, 56% less effort
                                    # (172 leak-free dev patients, 2026-12-13)
    cost_slack_questions: int = 0   # >0: use cost_slack only for the first N questions, then the most informative
    history_parts: str = "both"     # "both", "onset" (age symptoms began) or "terms" (past features)
    onset_mismatch: float = 0.2    # medical history: weight of a disease whose typical onset doesn't fit
    cost_weight: float = 0.0       # >0: prefer cheap questions (info / cost**w; costs in twentygenes/costs.py)
    demographic_filter: bool = False  # skip questions that don't fit the patient's sex or age
    picker: str = "ig"              # "ig": most informative; "confirm": the leading candidates' most
                                    # characteristic features (frequent in them, rare overall); "hybrid":
                                    # the most informative among those characteristic features
    confirm_units: int = 3          # confirm / hybrid: features of this many leading explanations
    asked_false_negative: float = -1.0  # >=0: separate noise for ANSWERED QUESTIONS (recorded symptoms
    asked_false_positive: float = -1.0  # keep answer_false_*); -1 = same as recorded
    no_evidence_cap: float = 0.0    # >0: total evidence (nats) "no" answers can put against one explanation
    # --- Symptoms the true disease doesn't explain (2026-12-15, off by default; Experiment 6) ---
    breadth_weight: float = 0.0     # >0: each recorded "yes" costs w x log(the disease's expected number of
                                    # features / median), so diseases listing many features don't win by
                                    # "explaining" stray findings. Asked questions are exempt
    yes_lr_cap: float = 0.0         # >0: no single "yes" favours an explanation by more than this many nats
    # Symptom weight vs DNA (2026-12-17, off by default; Experiments 8-9: 0.5 + temper_asked helps
    # single-cause patients but cuts the exact two-/three-cause set from 23% to 8%, so it stays off)
    pheno_temperature: float = 1.0  # <1: each RECORDED symptom's log-ratio vs "no cause" is scaled by this,
                                    # so a few stray findings move the ranking less and the DNA prior
                                    # counts for relatively more. Answered questions keep full weight
    temper_asked: bool = False      # True: answered questions are tempered by pheno_temperature too (Experiment 9;
                                    # tempering only recorded symptoms failed the published-patient benchmark)
    stop_confidence: float = 0.9
    max_questions: int = 10
