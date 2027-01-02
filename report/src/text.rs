// SPDX-License-Identifier: AGPL-3.0-or-later
//! The report's own words in English and Norwegian (bokmål). Every heading and note goes
//! through [`t`], so a new language is one more column.

use crate::model::{Fidelity, Lang, Light, Severity};

/// The text for `key` in `lang` ("?" for an unknown key, which debug builds and tests catch).
pub fn t(lang: Lang, key: &str) -> &'static str {
    let (en, nb) = match key {
        "results" => ("Results", "Resultater"),
        "result" => ("Result", "Resultat"),
        "goal" => ("Goal", "Mål"),
        "value" => ("Value", "Verdi"),
        "mean" => ("Mean", "Middel"),
        "range" => ("Range", "Spenn"),
        "peak" => ("Peak", "Topp"),
        "status" => ("Status", "Status"),
        "setup" => ("Set-up", "Oppsett"),
        "yours" => ("yours", "din"),
        "automatic" => ("automatic", "automatisk"),
        "settings" => ("Settings and their source", "Innstillinger og hvor de kommer fra"),
        "settings_note" => (
            "Where the values of the set-up come from. \u{201c}auto\u{201d} values were chosen by FluidCraft from the rule shown; you can override and lock them in the case.",
            "Hvor verdiene i oppsettet kommer fra. Verdier merket \u{201c}auto\u{201d} er valgt av FluidCraft etter regelen som står ved siden av; du kan overstyre og låse dem i caset.",
        ),
        "setting" => ("Setting", "Innstilling"),
        "source" => ("Source", "Kilde"),
        "user" => ("user", "bruker"),
        "default" => ("default", "standard"),
        "locked" => ("locked", "låst"),
        "convergence" => ("Convergence", "Konvergens"),
        "scenes" => ("Scenes", "Scener"),
        "findings" => ("Checks and warnings", "Kontroller og advarsler"),
        "no_findings" => ("The preflight check found nothing to warn about.", "Forhåndskontrollen fant ingenting å advare om."),
        "fix" => ("Fix", "Løsning"),
        "accepted" => ("Advice set aside, with the reason", "Råd som er satt til side, med begrunnelse"),
        "qa" => ("Quality assurance", "Kvalitetssikring"),
        "software" => ("Software", "Programvare"),
        "generated" => ("Generated (UTC)", "Laget (UTC)"),
        "input_hash" => ("Input hash (SHA-256 of case and part)", "Inndata-hash (SHA-256 av case og part)"),
        "case_file" => ("Case file", "Case-fil"),
        "part_file" => ("Part file", "Part-fil"),
        "run" => ("Run", "Kjøring"),
        "state" => ("State", "Tilstand"),
        "reason" => ("Ended because", "Stoppet fordi"),
        "run_failed" => ("The run failed", "Kjøringen feilet"),
        "run_wrong" => ("Not to be used", "Skal ikke brukes"),
        "steps" => ("Time steps", "Tidssteg"),
        "iterations" => ("Iterations", "Iterasjoner"),
        "iteration" => ("iteration", "iterasjon"),
        "sim_time" => ("Simulated time", "Simulert tid"),
        "wall_time" => ("Wall-clock time", "Klokketid"),
        "device" => ("Device", "Enhet"),
        "stored_run" => ("Stored run", "Lagret kjøring"),
        "res_field" => ("Measured over the cells (per grid level)", "Målt over cellene (per gitternivå)"),
        "res_level" => ("Level", "Nivå"),
        "res_cells" => ("Cells", "Celler"),
        "res_dns_share" => ("Δx ≤ 2η", "Δx ≤ 2η"),
        "res_all" => ("All cells", "Alle celler"),
        "no_goals" => ("No results to show: the case has not been run, or it has no reports.", "Ingen resultater å vise: caset er ikke kjørt, eller det har ingen rapporter."),
        "goals_note" => (
            "The value is the one at the end of the run, or the mean where it swings. The mean and the range are over the last quarter of the run, or over a report's own averaging window. The status says how much the value still moved over the last fifth of the run.",
            "Verdien er den ved slutten av kjøringen, eller middelverdien der den svinger. Middel og spenn er over den siste fjerdedelen av kjøringen, eller over rapportens eget midlingsvindu. Status sier hvor mye verdien fortsatt flyttet seg over den siste femdelen av kjøringen.",
        ),
        "reproduce" => (
            "Open the case file with the same FluidCraft version and run it to reproduce these results. The input hash changes if the case or the part changes.",
            "Åpne case-filen med samme FluidCraft-versjon og kjør den for å gjenskape resultatene. Inndata-hashen endres hvis caset eller parten endres.",
        ),
        "contents" => ("Contents", "Innhold"),
        "study" => ("Parameter study", "Parameterstudie"),
        "study_of" => ("of", "av"),
        "variant" => ("Variant", "Variant"),
        "envelope" => ("Envelope", "Envelope"),
        "worst" => ("Worst", "Verst"),
        "best" => ("Best", "Best"),
        "in_variant" => ("in", "i"),
        "lowest_highest" => ("Lowest and highest", "Lavest og høyest"),
        "lowest" => ("Lowest", "Lavest"),
        "highest" => ("Highest", "Høyest"),
        "to_pick_one" => (
            "To be sure which of them is best, run the study at Final: larger cells can turn two designs round.",
            "Kjør studien på Final for å være sikker på hvilken som er best. Med større celler kan to utforminger bytte plass.",
        ),
        "study_changed_since" => (
            "The case was changed after these runs, and the values are of the case as it was. Changed since:",
            "Caset er endret etter disse kjøringene, og verdiene gjelder caset slik det var. Endret siden:",
        ),
        "run_no" => ("run", "kjøring"),
        "still_changing" => (
            "The value was still on its way to another one when the run ended: let it run longer before you rely on it.",
            "Verdien var fortsatt på vei mot en annen da kjøringen sluttet: la den gå lenger før du stoler på den.",
        ),
        "governing" => ("Governing variant", "Dimensjonerende variant"),
        "governing_note" => ("worst for the most goals", "verst for flest mål"),
        "design_table" => ("Design table", "Designtabell"),
        "not_run" => ("not run", "ikke kjørt"),
        "failed" => ("failed", "feilet"),
        "parameters" => ("Parameters", "Parametre"),
        "panels" => ("Hull pressure panels", "Trykkpaneler på skroget"),
        "panel" => ("Panel", "Panel"),
        "peak_p" => ("Peak pressure", "Topptrykk"),
        "at" => ("At", "Ved"),
        "rise" => ("Rise time (10–90 %)", "Stigetid (10–90 %)"),
        "wet_area" => ("Wetted area at peak", "Våt flate ved topp"),
        "dry" => ("never wet", "aldri vått"),
        "worst_panel" => ("Worst panel", "Verste panel"),
        "health" => ("Numerical health", "Numerisk helse"),
        "check" => ("Check", "Kontroll"),
        "limit" => ("Limit", "Grense"),
        "ok" => ("OK", "OK"),
        "uncertainty" => ("Numerical uncertainty", "Numerisk usikkerhet"),
        "uncertainty_note" => (
            "From a family of grids (and time steps): how much the goal may still change with finer resolution. It covers discretisation error only, not modelling error (turbulence model, physics).",
            "Fra en familie av gitre (og tidssteg): hvor mye målet fortsatt kan endre seg med finere oppløsning. Dekker bare diskretiseringsfeil, ikke modellfeil (turbulensmodell, fysikk).",
        ),
        "worked_out" => ("How it is worked out", "Slik er den regnet ut"),
        "extrapolated" => ("Extrapolated", "Ekstrapolert"),
        "order" => ("Observed order", "Observert orden"),
        "u_total" => ("Uncertainty", "Usikkerhet"),
        "monotonic" => ("monotonic", "monoton"),
        "oscillatory" => ("oscillatory", "oscillerende"),
        "divergent" => ("divergent: no estimate", "divergent: intet estimat"),
        "conv_same" => ("converged", "konvergert"),
        "two_grids" => ("two grids: a first idea", "to gitre: et første anslag"),
        "resolution" => ("Grid resolution", "Gitteroppløsning"),
        "resolution_note" => (
            "The cell size against the absolute scales of the flow. A ratio of 1 or less meets the criterion; 3 means the cells are three times too large. The scales are estimates unless the solver measured the dissipation; see their source.",
            "Cellestørrelsen mot strømningens absolutte skalaer. Forhold 1 eller mindre oppfyller kriteriet; 3 betyr at cellene er tre ganger for store. Skalaene er estimater med mindre løseren har målt dissipasjonen; se kilden.",
        ),
        "criterion" => ("Criterion", "Kriterium"),
        "requires" => ("Requires", "Krever"),
        "grid_has" => ("Grid has", "Gitteret har"),
        "factor" => ("Cells too large by", "Cellene for store med"),
        "met" => ("met", "oppfylt"),
        "scales" => ("Scales of the flow", "Strømningens skalaer"),
        "near_limit" => ("near the limit", "nær grensen"),
        "over_limit" => ("over the limit", "over grensen"),
        "no_data" => ("no data", "ingen data"),
        "transient_goal" => ("transient: the peak is the result", "transient: toppverdien er resultatet"),
        _ => {
            debug_assert!(false, "no report text for `{key}`");
            ("?", "?")
        }
    };
    match lang {
        Lang::En => en,
        Lang::Nb => nb,
    }
}

/// How a run ended, in words; what is none of the states stays as it is.
pub fn state(lang: Lang, state: &str) -> &str {
    match (lang, state) {
        (Lang::Nb, "finished") => "ferdig",
        (Lang::Nb, "stopped") => "stoppet",
        (Lang::Nb, "failed") => "feilet",
        (Lang::Nb, "running") => "pågår",
        _ => state,
    }
}

/// How many errors and warnings there are: "1 error and 2 warnings".
pub fn problems(lang: Lang, errors: usize, warnings: usize) -> String {
    let nb = lang == Lang::Nb;
    let of = |n: usize, one: &str, more: &str| (n > 0).then(|| format!("{n} {}", if n == 1 { one } else { more }));
    let e = if nb { of(errors, "feil", "feil") } else { of(errors, "error", "errors") };
    let w = if nb { of(warnings, "advarsel", "advarsler") } else { of(warnings, "warning", "warnings") };
    e.into_iter().chain(w).collect::<Vec<_>>().join(if nb { " og " } else { " and " })
}

/// The badge of a result, with what it means. "Draft" is the name of a run's fidelity, so the
/// badge does not say it: a Final run is not verified either before a mesh study is done.
pub fn fidelity(lang: Lang, f: Fidelity) -> (&'static str, &'static str) {
    let nb = lang == Lang::Nb;
    match f {
        Fidelity::Preview => (
            if nb { "Grovt svar" } else { "Rough answer" },
            if nb { "Til å se trender. Ikke bruk tallene til dimensjonering." } else { "For trends. Do not size anything on these numbers." },
        ),
        Fidelity::Draft => (
            if nb { "Ikke verifisert" } else { "Not verified" },
            if nb {
                "Ett case, uten mesh- og tidsstegstudie. Usikkerheten er ikke kvantifisert."
            } else {
                "Single case without a mesh and time-step study. The uncertainty is not quantified."
            },
        ),
        Fidelity::Verified => (
            if nb { "Verifisert" } else { "Verified" },
            if nb {
                "Kjøringer på tre mesh gir den numeriske usikkerheten, som er oppgitt for hovedverdiene."
            } else {
                "Runs on three meshes give the numerical uncertainty, stated for the main values."
            },
        ),
    }
}

pub fn light(lang: Lang, l: Light) -> &'static str {
    let nb = lang == Lang::Nb;
    match l {
        Light::Green => {
            if nb {
                "konvergert"
            } else {
                "converged"
            }
        }
        Light::Yellow => {
            if nb {
                "nesten"
            } else {
                "nearly"
            }
        }
        Light::Red => {
            if nb {
                "ikke konvergert"
            } else {
                "not converged"
            }
        }
        Light::Grey => {
            if nb {
                "for lite data"
            } else {
                "too little data"
            }
        }
    }
}

/// How an uncertainty was worked out ([`crate::uncertainty::Estimate::rule`], which is written in English).
pub fn rule(lang: Lang, rule: &str) -> String {
    const NB: [(&str, &str); 16] = [
        ("GCI for two grids", "GCI for to gitre"),
        ("GCI with safety factor", "GCI med sikkerhetsfaktor"),
        ("oscillatory:", "svinger:"),
        ("with the observed order", "med den observerte ordenen"),
        ("the observed order could not be computed", "den observerte ordenen lot seg ikke regne ut"),
        ("observed order", "den observerte ordenen"),
        ("is outside", "er utenfor"),
        (" is used", " er brukt"),
        ("with the order", "med ordenen"),
        ("the scheme should have; a third grid would show the order it has", "som metoden skal ha; et tredje gitter ville vist hvilken den har"),
        ("the scheme should have, and at least", "som metoden skal ha, og minst"),
        (", and |f − f₁| for a run on coarser cells than the finest", ", og |f − f₁| for en kjøring med grovere celler enn den fineste"),
        ("combined as", "satt sammen som"),
        ("the two finest grids agree to round-off", "de to fineste gitrene gir samme svar"),
        // where there is no estimate
        ("needs two grids, and three to show the order", "krever to gitre, og tre for å vise ordenen"),
        ("differences grow with refinement: the grids are not fine enough for an estimate", "forskjellene vokser når cellene blir mindre: gitrene er ikke fine nok til et anslag"),
    ];
    if lang == Lang::En {
        return rule.into();
    }
    let (how, runs) = rule.split_once(". From runs ").map_or((rule, None), |(how, runs)| (how, Some(runs)));
    let how = NB.iter().fold(how.to_string(), |t, (en, nb)| t.replace(en, nb));
    runs.map_or(how.clone(), |r| format!("{how}. Fra kjøring {}", r.replace(" and ", " og ")))
}

pub fn severity(lang: Lang, s: Severity) -> &'static str {
    let nb = lang == Lang::Nb;
    match s {
        Severity::Error => {
            if nb {
                "Feil"
            } else {
                "Error"
            }
        }
        Severity::Warning => {
            if nb {
                "Advarsel"
            } else {
                "Warning"
            }
        }
        Severity::Info => "Info",
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn problems_are_counted_in_words() {
        let en = |e, w| problems(Lang::En, e, w);
        assert_eq!([en(1, 0), en(0, 1), en(1, 2), en(3, 1)], ["1 error", "1 warning", "1 error and 2 warnings", "3 errors and 1 warning"]);
        assert_eq!(problems(Lang::Nb, 1, 2), "1 feil og 2 advarsler");
    }

    /// Every way an uncertainty is worked out has its words in Norwegian.
    #[test]
    fn how_an_uncertainty_is_worked_out_is_told_in_norwegian() {
        use crate::uncertainty::estimate;
        let grids = [
            vec![(1.0, 1.0)],
            vec![(2.0, 1.1), (1.0, 1.0)],
            vec![(2.25, 1.5), (1.5, 1.2), (1.0, 1.07)],
            vec![(2.25, 1.9), (1.5, 1.05), (1.0, 1.0)],
            vec![(2.25, 0.99), (1.5, 1.02), (1.0, 1.0)],
            vec![(4.0, 1.05), (2.0, 1.1), (1.0, 0.9)],
            vec![(2.25, 1.15), (1.5, 1.1), (1.0, 1.0)],
            vec![(2.25, 2.1), (1.5, 2.0), (1.0, 2.0)],
        ];
        for g in &grids {
            let steps = (g.len() > 2).then_some([(1e-3, 1.0), (5e-4, 1.1)]);
            let e = estimate("Drag force", "N", g, steps, 2.0).of_a_coarser(1.3);
            let (en, nb) = (rule(Lang::En, &e.rule), rule(Lang::Nb, &format!("{}. From runs 5 (Draft) and 1 (Standard)", e.rule)));
            assert_eq!(en, e.rule);
            let left: Vec<&str> = nb.split([' ', ',', ':', ';', '.']).filter(|w| ["the", "with", "and", "order", "grid", "grids", "is", "at", "From"].contains(w)).collect();
            assert!(left.is_empty() && nb.ends_with("Fra kjøring 5 (Draft) og 1 (Standard)"), "{left:?} in {nb:?}");
        }
    }

    #[test]
    fn a_state_has_a_word_in_norwegian() {
        assert_eq!([state(Lang::En, "finished"), state(Lang::Nb, "finished"), state(Lang::Nb, "not run yet")], ["finished", "ferdig", "not run yet"]);
    }
}
