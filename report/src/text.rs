// SPDX-License-Identifier: AGPL-3.0-or-later
//! The report's own words in English and Norwegian (bokmål). Every heading and note goes
//! through [`t`], so a new language is one more column.

use crate::model::{Fidelity, Lang, Light, Severity};

/// The text for `key` in `lang` ("?" for an unknown key, which debug builds and tests catch).
pub fn t(lang: Lang, key: &str) -> &'static str {
    let (en, nb) = match key {
        "results" => ("Results", "Resultater"),
        "goal" => ("Goal", "Mål"),
        "value" => ("Value", "Verdi"),
        "mean" => ("Mean (window)", "Middel (vindu)"),
        "range" => ("Range in window", "Spenn i vinduet"),
        "peak" => ("Peak", "Topp"),
        "drift" => ("Drift", "Drift"),
        "status" => ("Status", "Status"),
        "setup" => ("Set-up", "Oppsett"),
        "yours" => ("yours", "din"),
        "automatic" => ("automatic", "automatisk"),
        "settings" => ("Settings and their source", "Innstillinger og hvor de kommer fra"),
        "settings_note" => (
            "Every value the run used. \u{201c}auto\u{201d} values were chosen by FluidCraft from the rule shown; you can override and lock them in the case.",
            "Alle verdier kjøringen brukte. Verdier merket \u{201c}auto\u{201d} er valgt av FluidCraft etter regelen som står ved siden av; du kan overstyre og låse dem i caset.",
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
        "qa" => ("Quality assurance", "Kvalitetssikring"),
        "software" => ("Software", "Programvare"),
        "generated" => ("Generated (UTC)", "Laget (UTC)"),
        "input_hash" => ("Input hash (SHA-256 of case and part)", "Inndata-hash (SHA-256 av case og part)"),
        "case_file" => ("Case file", "Case-fil"),
        "part_file" => ("Part file", "Part-fil"),
        "run" => ("Run", "Kjøring"),
        "state" => ("State", "Tilstand"),
        "reason" => ("Ended because", "Stoppet fordi"),
        "steps" => ("Time steps", "Tidssteg"),
        "sim_time" => ("Simulated time", "Simulert tid"),
        "wall_time" => ("Wall-clock time", "Klokketid"),
        "device" => ("Device", "Enhet"),
        "stored_run" => ("Stored run", "Lagret kjøring"),
        "res_field" => ("Measured over the cells (per grid level)", "Målt over cellene (per gitternivå)"),
        "res_level" => ("Level", "Nivå"),
        "res_cells" => ("Cells", "Celler"),
        "res_dns_share" => ("Δx ≤ 2η", "Δx ≤ 2η"),
        "res_all" => ("All cells", "Alle celler"),
        "no_goals" => ("The case has no reports to show.", "Caset har ingen rapportverdier å vise."),
        "goals_note" => (
            "Steady goals show the mean over the last part of the run, and the status says whether it has stopped moving. Transient goals (a drop, an impact) show their peak.",
            "Stasjonære mål viser middelverdien over siste del av kjøringen, og status sier om den har sluttet å flytte seg. Transiente mål (et fall, et anslag) viser toppverdien.",
        ),
        "reproduce" => (
            "Open the case file with the same FluidCraft version and run it to reproduce these results. The input hash changes if the case or the part changes.",
            "Åpne case-filen med samme FluidCraft-versjon og kjør den for å gjenskape resultatene. Inndata-hashen endres hvis caset eller parten endres.",
        ),
        "contents" => ("Contents", "Innhold"),
        "study" => ("Parameter study", "Parameterstudie"),
        "variant" => ("Variant", "Variant"),
        "envelope" => ("Envelope", "Envelope"),
        "worst" => ("Worst", "Verst"),
        "best" => ("Best", "Best"),
        "in_variant" => ("in", "i"),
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
        "extrapolated" => ("Extrapolated", "Ekstrapolert"),
        "order" => ("Observed order", "Observert orden"),
        "u_total" => ("Uncertainty", "Usikkerhet"),
        "monotonic" => ("monotonic", "monoton"),
        "oscillatory" => ("oscillatory", "oscillerende"),
        "divergent" => ("divergent: no estimate", "divergent: intet estimat"),
        "conv_same" => ("converged", "konvergert"),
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

pub fn fidelity(lang: Lang, f: Fidelity) -> (&'static str, &'static str) {
    let nb = lang == Lang::Nb;
    match f {
        Fidelity::Preview => (
            if nb { "Forhåndsvisning" } else { "Preview" },
            if nb { "Grov kjøring for trender. Ikke bruk tallene til dimensjonering." } else { "Coarse run for trends. Do not size anything on these numbers." },
        ),
        Fidelity::Draft => (
            if nb { "Utkast" } else { "Draft" },
            if nb {
                "Ett case, uten mesh- og tidsstegstudie. Usikkerheten er ikke kvantifisert."
            } else {
                "Single case without a mesh and time-step study. The uncertainty is not quantified."
            },
        ),
        Fidelity::Verified => (
            if nb { "Verifisert" } else { "Verified" },
            if nb { "Mesh- og tidsstegstudie gjort; usikkerhet oppgitt for hovedmålene." } else { "Mesh and time-step study done; uncertainty stated for the main goals." },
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
