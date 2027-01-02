// SPDX-License-Identifier: AGPL-3.0-or-later
//! Wind comfort for people on foot round buildings: how much of the time it blows too hard where they walk,
//! stand and sit, and how often the wind is dangerous ("Pedestrian wind comfort" in SimScale).
//!
//! The flow round the buildings is run once for each direction of the wind. Round sharp edges it looks the same
//! at every speed, so at a point near the ground the wind is a fixed share γ of the wind at the reference height.
//! The wind climate of the place says how often the wind comes from each direction and how strong it is then, as
//! a Weibull distribution. The share of the time the wind at the point is above a threshold U_t is
//!
//! ```text
//! P(U > U_t) = Σ_d p_d exp(−(U_t / (c γ_d A_d))^k_d)
//! ```
//!
//! with p, A and k the share of the time, the scale and the shape of each direction, and c the wind at the
//! reference height over the site for each m/s at the weather station ([`WindClimate::at_site`]).
//!
//! A standard turns that into a class ([`WindStandard`]):
//!
//! * **NEN 8100** (2006, *Windhinder en windgevaar in de gebouwde omgeving*): the share of the time above 5 m/s,
//!   in five classes A to E, each good, moderate or poor for walking through, strolling and sitting.
//! * **Lawson** (2001, *Building Aerodynamics*, Imperial College Press): the speed that is passed 5 % of the
//!   time, by what people do there.
//! * **Lawson LDDC**, the scale of the City of London (2019, *Wind Microclimate Guidelines for Developments in
//!   the City of London*): the same, with sitting in two classes and one class for walking.
//!
//! All three take the mean wind of an hour. Danger has a threshold of its own in each.

use crate::particles::gamma;
use crate::units::In;
use crate::wind::WindProfile;
use serde::{Deserialize, Serialize};

fn station_height() -> f64 {
    10.0
}

fn open_land() -> f64 {
    WindClimate::OPEN_LAND
}

/// One direction of a wind climate: how often the wind comes from there and how strong it is then.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct WindSector {
    /// The bearing the wind comes from in the middle of the sector, degrees clockwise from north (270: from
    /// the west).
    pub from: f64,
    /// How much of the time it comes from there, %.
    pub percent: f64,
    /// Weibull scale of the speed, m/s (a little above the mean speed).
    pub scale: f64,
    /// Weibull shape of the speed (about 2; lower where the wind varies more).
    pub shape: f64,
}

impl WindSector {
    /// The share of this direction's time the wind is above `speed` (m/s).
    pub fn above(&self, speed: f64) -> f64 {
        if speed <= 0.0 {
            1.0
        } else {
            (-(speed / self.scale).powf(self.shape)).exp()
        }
    }

    /// How much of all the time the wind comes from here and is above `speed` (m/s) at a point where it is `there` of
    /// the wind at the weather station, %.
    fn percent_above(&self, speed: f64, there: f64) -> f64 {
        if self.percent > 0.0 && there > 0.0 {
            self.percent * self.above(speed / there)
        } else {
            0.0
        }
    }

    /// The mean speed of this direction, m/s.
    pub fn mean(&self) -> f64 {
        self.scale * gamma(1.0 + 1.0 / self.shape)
    }
}

/// The wind of a place over the years: how much of the time it comes from each direction, and how strong it is.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct WindClimate {
    /// The place, and where the numbers are from.
    #[serde(default)]
    pub place: String,
    /// Height above the ground the speeds are for, m (10 m at a weather station).
    #[serde(default = "station_height")]
    pub height: f64,
    /// Roughness length of the land round the weather station, m (0.03 m: open grass land).
    #[serde(default = "open_land")]
    pub roughness_length: f64,
    /// How much of the time there is no wind, %.
    #[serde(default)]
    pub calm: f64,
    pub sectors: Vec<WindSector>,
}

impl WindClimate {
    /// Roughness length of open grass land, where weather stations stand, m.
    pub const OPEN_LAND: f64 = 0.03;

    /// What is wrong with it, in words; None when it can be used.
    pub fn problem(&self) -> Option<String> {
        if self.sectors.is_empty() {
            return Some("the wind climate has no directions".into());
        }
        for s in &self.sectors {
            if !s.from.is_finite() {
                return Some("a direction of the wind climate is no number".into());
            }
            if !(s.percent.is_finite() && s.percent >= 0.0) {
                return Some(format!("wind from {}°: the share of the time must be 0 % or more", s.from));
            }
            if s.percent > 0.0 && !(s.scale.is_finite() && s.scale > 0.0) {
                return Some(format!("wind from {}°: the Weibull scale must be above 0 m/s", s.from));
            }
            if s.percent > 0.0 && !(0.5..=10.0).contains(&s.shape) {
                return Some(format!("wind from {}°: the Weibull shape must be between 0.5 and 10 (usually about 2)", s.from));
            }
        }
        for (i, s) in self.sectors.iter().enumerate() {
            if self.sectors[..i].iter().any(|o| apart(o.from, s.from) < 0.01) {
                return Some(format!("wind from {}° is there twice", s.from));
            }
        }
        if !(self.calm.is_finite() && self.calm >= 0.0) {
            return Some("the share of the time without wind must be 0 % or more".into());
        }
        let total = self.total();
        if (total - 100.0).abs() > 1.0 {
            return Some(format!("the directions and the time without wind add up to {total:.1} %, not 100 %"));
        }
        if !(self.roughness_length.is_finite() && self.roughness_length > 0.0) {
            return Some("the roughness length at the weather station must be above zero (open grass land: 0.03 m)".into());
        }
        if !(self.height.is_finite() && self.height > 0.0) {
            return Some("the height of the wind measurements must be above zero (usually 10 m)".into());
        }
        None
    }

    fn total(&self) -> f64 {
        self.calm + self.sectors.iter().map(|s| s.percent).sum::<f64>()
    }

    /// The mean speed at the weather station, m/s.
    pub fn mean(&self) -> f64 {
        self.sectors.iter().filter(|s| s.percent > 0.0).map(|s| s.percent * s.mean()).sum::<f64>() / self.total()
    }

    /// The wind at the reference height of the site's `profile` for each m/s at the weather station.
    ///
    /// High above both the wind is the same. Over rougher ground more of it is lost on the way down: the friction
    /// velocity follows the roughness length to the power 0.07 (the terrain factor of EN 1991-1-4, 4.3.2), and
    /// each profile is the log law.
    pub fn at_site(&self, profile: &WindProfile) -> f64 {
        let (z0, z0_station) = (profile.roughness_length, self.roughness_length);
        let log = |z: f64, z0: f64| ((z + z0) / z0).ln();
        (z0 / z0_station).powf(0.07) * log(profile.reference_height, z0) / log(self.height, z0_station)
    }

    /// The share of the time the wind is above `speed` (m/s) at a point where it is `share(bearing)` of the wind
    /// at the weather station when it comes from `bearing`.
    pub fn above(&self, speed: f64, share: impl Fn(f64) -> f64) -> f64 {
        self.sectors.iter().map(|s| s.percent_above(speed, share(s.from))).sum::<f64>() / self.total()
    }

    /// The bearing most of the time above `speed` (m/s) comes from at such a point; None when the wind never passes it.
    pub fn mostly_from(&self, speed: f64, share: impl Fn(f64) -> f64) -> Option<f64> {
        let parts = self.sectors.iter().map(|s| (s.from, s.percent_above(speed, share(s.from))));
        parts.filter(|(_, p)| *p > 0.0).max_by(|a, b| a.1.total_cmp(&b.1)).map(|(from, _)| from)
    }
}

/// Degrees between two bearings, 0 to 180.
fn apart(a: f64, b: f64) -> f64 {
    let d = (a - b).rem_euclid(360.0);
    d.min(360.0 - d)
}

/// The bearings of `n` directions, evenly spread from north.
pub fn bearings(n: usize) -> Vec<f64> {
    (0..n).map(|i| i as f64 * 360.0 / n as f64).collect()
}

/// A value at `bearing` from those at evenly spread bearings from north ([`bearings`]): straight between the two
/// beside it.
pub fn at_bearing(values: &[f64], bearing: f64) -> f64 {
    let n = values.len();
    let x = bearing.rem_euclid(360.0) * n as f64 / 360.0;
    let i = x.floor() as usize;
    let t = x - i as f64;
    let (a, b) = (values[i % n], values[(i + 1) % n]);
    if t < 1e-9 {
        a
    } else {
        a + t * (b - a)
    }
}

/// The standard a wind comfort study goes by.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum WindStandard {
    /// NEN 8100, the Dutch standard: how much of the time the wind passes 5 m/s.
    #[default]
    Nen8100,
    /// Lawson's criteria of 2001: the speed the wind passes 5 % of the time.
    Lawson,
    /// The Lawson criteria of the City of London (LDDC): the same, with sitting in two classes.
    LawsonLddc,
}

/// A class of a [`WindStandard`].
#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub struct WindClass {
    pub name: &'static str,
    /// What the place is good for.
    pub good_for: &'static str,
    /// The wind is above this speed (m/s) …
    pub speed: f64,
    /// … less than this share of the time.
    pub share: f64,
}

/// How often the wind is dangerous, by a [`WindStandard`].
#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub struct WindDanger {
    pub what: &'static str,
    /// The wind is above this speed (m/s) …
    pub speed: f64,
    /// … this share of the time or more.
    pub share: f64,
}

const fn class(name: &'static str, good_for: &'static str, speed: f64, share: f64) -> WindClass {
    WindClass { name, good_for, speed, share }
}

const fn danger(what: &'static str, speed: f64, share: f64) -> WindDanger {
    WindDanger { what, speed, share }
}

/// A class that takes what the ones before it do not.
const REST: f64 = f64::INFINITY;

impl WindStandard {
    pub const ALL: [WindStandard; 3] = [WindStandard::Nen8100, WindStandard::Lawson, WindStandard::LawsonLddc];

    pub fn label(self) -> &'static str {
        match self {
            WindStandard::Nen8100 => "NEN 8100",
            WindStandard::Lawson => "Lawson",
            WindStandard::LawsonLddc => "Lawson LDDC (City of London)",
        }
    }

    /// The height above the ground the wind is judged at, m.
    pub fn height(self) -> f64 {
        match self {
            WindStandard::Nen8100 => 1.75,
            WindStandard::Lawson | WindStandard::LawsonLddc => 1.5,
        }
    }

    /// Its classes, the calmest first. A place is in the first one whose words hold.
    pub fn classes(self) -> &'static [WindClass] {
        match self {
            WindStandard::Nen8100 => {
                const C: [WindClass; 5] = [
                    class("A", "Good for sitting, strolling and walking", 5.0, 0.025),
                    class("B", "Good for strolling and walking, moderate for sitting", 5.0, 0.05),
                    class("C", "Good for walking, moderate for strolling, poor for sitting", 5.0, 0.10),
                    class("D", "Moderate for walking, poor for strolling and sitting", 5.0, 0.20),
                    class("E", "Poor for all", 5.0, REST),
                ];
                &C
            }
            WindStandard::Lawson => {
                const C: [WindClass; 5] = [
                    class("A", "Sitting", 4.0, 0.05),
                    class("B", "Standing", 6.0, 0.05),
                    class("C", "Strolling", 8.0, 0.05),
                    class("D", "Walking with an errand", 10.0, 0.05),
                    class("E", "Uncomfortable", 10.0, REST),
                ];
                &C
            }
            WindStandard::LawsonLddc => {
                const C: [WindClass; 5] = [
                    class("A", "Sitting often", 2.5, 0.05),
                    class("B", "Sitting now and then", 4.0, 0.05),
                    class("C", "Standing", 6.0, 0.05),
                    class("D", "Walking", 8.0, 0.05),
                    class("E", "Uncomfortable", 8.0, REST),
                ];
                &C
            }
        }
    }

    /// When the wind is dangerous, the worst last.
    pub fn dangers(self) -> &'static [WindDanger] {
        match self {
            WindStandard::Nen8100 => {
                const D: [WindDanger; 2] = [danger("Limited risk", 15.0, 0.0005), danger("Dangerous", 15.0, 0.003)];
                &D
            }
            WindStandard::Lawson => {
                const D: [WindDanger; 2] = [danger("Unsafe for the frail and for cyclists", 15.0, 0.000_23), danger("Unsafe for all", 20.0, 0.000_23)];
                &D
            }
            WindStandard::LawsonLddc => {
                const D: [WindDanger; 1] = [danger("Unsafe", 15.0, 0.000_22)];
                &D
            }
        }
    }

    /// The class of a place where the wind is above a speed (m/s) `above(speed)` of the time: its number in
    /// [`WindStandard::classes`].
    pub fn class_of(self, above: impl Fn(f64) -> f64) -> usize {
        let c = self.classes();
        c.iter().position(|c| above(c.speed) < c.share).unwrap_or(c.len() - 1)
    }

    /// The danger of such a place: its number in [`WindStandard::dangers`], None where there is none.
    pub fn danger_of(self, above: impl Fn(f64) -> f64) -> Option<usize> {
        self.dangers().iter().rposition(|d| above(d.speed) >= d.share)
    }

    /// Whether gusts count in it beside the mean wind ([`gust_equivalent`]): in the guidelines of the City of London.
    pub fn counts_gusts(self) -> bool {
        self == WindStandard::LawsonLddc
    }
}

/// The gust-equivalent mean: how strong an even wind is as hard to be in as the gusts of one with the mean speed `mean` and
/// the standard deviation `swings`. The gusts are 3.5 deviations above the mean, and 1.85 times the mean is what they are
/// in a wind that swings as wind mostly does.
pub fn gust_equivalent(mean: f64, swings: f64) -> f64 {
    (mean + 3.5 * swings) / 1.85
}

// ---------------------------------------------------------------- the study

/// A study of the wind comfort round the buildings of a case (`[wind_comfort]` in the case file): the flow is run
/// for the wind from each direction, and the wind climate of the place and a standard say what it is like to be
/// there.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct WindComfort {
    /// The directions the wind is run from, evenly spread from north.
    pub directions: usize,
    /// The standard whose classes and danger limits hold.
    pub standard: WindStandard,
    /// Height above the ground the wind is measured at, m. None: the standard's own ([`WindStandard::height`]).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub height: Option<f64>,
    /// The bearing the case's y axis points to, degrees clockwise from north. None: north for buildings that stand
    /// as they were drawn, and as far round as they have been turned about the vertical.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub y_axis: Option<f64>,
    /// The ground the map is of, m: `[x_min, y_min, x_max, y_max]`. None: round the buildings, once the height
    /// of the tallest to each side.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub area: Option<[f64; 4]>,
    /// Metres from one point of the map to the next. None: a round number that gives about 150 along its longer side.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub spacing: Option<f64>,
    /// Whether gusts count: the wind at a place is then the gust-equivalent mean where that is above the mean
    /// ([`gust_equivalent`]). None: as the standard has it ([`WindStandard::counts_gusts`]).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub gusts: Option<bool>,
    /// The wind of the place. The directions run without it; the classes need it.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub climate: Option<WindClimate>,
}

impl Default for WindComfort {
    fn default() -> Self {
        WindComfort { directions: 12, standard: WindStandard::default(), height: None, y_axis: None, area: None, spacing: None, gusts: None, climate: None }
    }
}

/// What the wind is like at a point, by a standard.
#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub struct PointWind {
    /// Its number in [`WindStandard::classes`].
    pub class: usize,
    /// Its number in [`WindStandard::dangers`]; None where the wind is not dangerous.
    pub danger: Option<usize>,
    /// How much of the time the wind is above the speed of the standard's first class, %.
    pub percent: f64,
    /// The speed the wind passes 5 % of the time, m/s.
    pub strong: f64,
    /// The mean speed over the years, m/s, whether gusts count or not.
    pub mean: f64,
}

impl WindComfort {
    /// The fewest and the most directions.
    pub const DIRECTIONS: std::ops::RangeInclusive<usize> = 4..=36;

    /// What is wrong with it, in words; None when it can be used.
    pub fn problem(&self) -> Option<String> {
        if !Self::DIRECTIONS.contains(&self.directions) {
            return Some(format!("the wind must come from {} to {} directions (12, 16 and 36 are usual)", Self::DIRECTIONS.start(), Self::DIRECTIONS.end()));
        }
        if self.height.is_some_and(|h| !(h > 0.0 && h <= 100.0)) {
            return Some("the height the wind is measured at must be above the ground, at most 100 m (people: 1.5 to 1.75 m)".into());
        }
        if self.y_axis.is_some_and(|b| !b.is_finite()) {
            return Some("the bearing of the y axis must be a number of degrees".into());
        }
        if self.area.is_some_and(|[x0, y0, x1, y1]| ![x0, y0, x1, y1].iter().all(|v| v.is_finite()) || x1 <= x0 || y1 <= y0) {
            return Some("the area must be [x_min, y_min, x_max, y_max] in metres, with the largest last".into());
        }
        if self.spacing.is_some_and(|s| !(s > 0.0 && s.is_finite())) {
            return Some("the distance between the points of the map must be above 0 m".into());
        }
        self.climate.as_ref().and_then(|c| c.problem())
    }

    /// Height above the ground the wind is measured at, m.
    pub fn height(&self) -> f64 {
        self.height.unwrap_or(self.standard.height())
    }

    /// Whether gusts count beside the mean wind.
    pub fn counts_gusts(&self) -> bool {
        self.gusts.unwrap_or(self.standard.counts_gusts())
    }
}

impl WindClimate {
    /// What the wind is like, by `standard`, at a point where it is `share(bearing)` of the wind at the weather station
    /// when it comes from `bearing`.
    pub fn judge(&self, standard: WindStandard, share: impl Fn(f64) -> f64) -> PointWind {
        let above = |speed: f64| self.above(speed, &share);
        // the speed passed 5 % of the time: between none and one that is never passed
        let most = self.sectors.iter().map(|s| share(s.from) * s.scale * 40f64.powf(1.0 / s.shape)).filter(|v| v.is_finite()).fold(0.0, f64::max);
        let (mut lo, mut hi) = (0.0, most);
        for _ in 0..40 {
            let mid = 0.5 * (lo + hi);
            if above(mid) > 0.05 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        PointWind { class: standard.class_of(above), danger: standard.danger_of(above), percent: 100.0 * above(standard.classes()[0].speed), strong: hi, mean: self.mean_at(&share) }
    }

    /// The mean speed over the years at such a point, m/s.
    pub fn mean_at(&self, share: impl Fn(f64) -> f64) -> f64 {
        self.sectors.iter().filter(|s| s.percent > 0.0).map(|s| s.percent * share(s.from) * s.mean()).sum::<f64>() / self.total()
    }
}

// ---------------------------------------------------------------- the map

/// The most points a map may have.
pub const MOST_POINTS: usize = 100_000;

/// The places on the ground a study measures the wind over: a grid in the axes the case has when it is not turned.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct GroundMap {
    /// The place of the first point, m.
    pub first: [f64; 2],
    /// Metres from one point to the next.
    pub spacing: f64,
    /// Points along x and along y.
    pub count: [usize; 2],
}

impl GroundMap {
    /// The points every `spacing` m within `area` (`[x_min, y_min, x_max, y_max]`), at whole numbers of spacings
    /// from the origin.
    pub fn over(area: [f64; 4], spacing: f64) -> Result<GroundMap, String> {
        // (a side that is a whole number of spacings keeps its last point)
        let first = [0, 1].map(|a| (area[a] / spacing - 1e-6).ceil());
        let steps = [0, 1].map(|a| (area[a + 2] / spacing + 1e-6).floor() - first[a]);
        if steps[0] < 1.0 || steps[1] < 1.0 {
            return Err(format!("the map has no room for points {spacing} apart: make the area larger or the points closer", spacing = In(spacing, "m")));
        }
        let n = (steps[0] + 1.0) * (steps[1] + 1.0);
        if n > MOST_POINTS as f64 {
            let wide = spacing * (n / MOST_POINTS as f64).sqrt();
            return Err(format!(
                "the map would have {n:.0} points {spacing} apart, and {MOST_POINTS} is the most: put them {} apart, or make the area smaller",
                In(round_up(wide), "m"),
                spacing = In(spacing, "m")
            ));
        }
        Ok(GroundMap { first: first.map(|i| i * spacing), spacing, count: steps.map(|s| s as usize + 1) })
    }

    pub fn len(&self) -> usize {
        self.count[0] * self.count[1]
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// The place of point `i`, m: along x first, then along y.
    pub fn point(&self, i: usize) -> [f64; 2] {
        let (x, y) = (i % self.count[0], i / self.count[0]);
        [self.first[0] + x as f64 * self.spacing, self.first[1] + y as f64 * self.spacing]
    }

    /// The point nearest (`x`, `y`), when the map reaches there.
    pub fn nearest(&self, x: f64, y: f64) -> Option<usize> {
        let i = [(x - self.first[0]) / self.spacing, (y - self.first[1]) / self.spacing].map(f64::round);
        let on = |a: usize| i[a] >= 0.0 && i[a] < self.count[a] as f64;
        (on(0) && on(1)).then(|| i[1] as usize * self.count[0] + i[0] as usize)
    }
}

/// The next round number from `v` up: 1, 2, 2.5 or 5 times a power of ten.
pub fn round_up(v: f64) -> f64 {
    let ten = 10f64.powf(v.log10().floor());
    [1.0, 2.0, 2.5, 5.0].into_iter().map(|k| k * ten).find(|s| *s >= v * (1.0 - 1e-9)).unwrap_or(10.0 * ten)
}

// ---------------------------------------------------------------- measured wind

/// One hour at a weather station: its mean speed (m/s) and the bearing the wind came from, None when it was calm
/// or came from no one direction.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct WindHour {
    pub speed: f64,
    pub from: Option<f64>,
}

/// The hours of a weather service's file, and how many of its lines had no wind in them.
#[derive(Clone, Debug, PartialEq)]
pub struct WindHours {
    pub hours: Vec<WindHour>,
    pub left_out: usize,
    /// The columns they were read from, as the file names them.
    pub speed_column: String,
    pub direction_column: String,
}

/// The unit of a speed column in m/s, from what its header says in brackets or its name.
fn speed_unit(header: &str) -> Option<f64> {
    let h = header.to_lowercase();
    let (name, unit) = crate::table::split_header(&h);
    Some(match unit.replace(' ', "").as_str() {
        "" => {
            if name == "sknt" || name.ends_with("_kn") || name.ends_with("_kt") {
                1852.0 / 3600.0
            } else if name.ends_with("_kmh") {
                1.0 / 3.6
            } else if name.ends_with("_mph") {
                0.44704
            } else {
                1.0
            }
        }
        "m/s" | "ms-1" | "m.s-1" | "ms^-1" | "mps" => 1.0,
        "km/h" | "kmh" | "kph" | "km/t" => 1.0 / 3.6,
        "kn" | "kt" | "kts" | "knots" | "knop" => 1852.0 / 3600.0,
        "mph" | "mp/h" => 0.44704,
        "0.1m/s" => 0.1,
        _ => return None,
    })
}

/// How well a column's name fits the hourly mean speed of the wind (or its direction): lower is better, None not
/// at all.
fn fits(header: &str, direction: bool) -> Option<usize> {
    let name = crate::table::split_header(&header.to_lowercase()).0.replace(['_', '-'], " ");
    let words = |w: &[&str]| w.iter().any(|w| name.contains(w));
    if words(&["gust", "max", "kast", "høyeste", "min ", "std"]) {
        return None;
    }
    // FH and FF: the hour's and the last ten minutes' mean in the files of KNMI
    let named: &[&str] = if direction { &["vindretning", "dd", "drct", "wdir", "wd", "dir"] } else { &["middelvind", "fh", "ff", "sknt", "wspd", "ws"] };
    if let Some(i) = named.iter().position(|n| *n == name) {
        return Some(i);
    }
    let wind = words(&["wind", "vind"]);
    let what = if direction { words(&["direction", "retning", "bearing", "from"]) } else { words(&["speed", "hastighet", "styrke"]) };
    (what && wind).then_some(named.len()).or((what && !wind && name.split(' ').count() == 1).then_some(named.len() + 1))
}

/// The cells of a line, without the quotes round them.
fn split(line: &str, delimiter: char) -> Vec<&str> {
    line.split(delimiter).map(|c| c.trim().trim_matches('"').trim()).collect()
}

/// Read the hours of wind in the text of a CSV file as weather services give it: one line for each hour, with a
/// column for the mean speed and one for the direction the wind comes from. The columns are found by their names
/// (those of MET Norway's seklima.met.no, KNMI, Open-Meteo and the ASOS stations among them) or given as
/// `columns`: speed, then direction. What stands before the header, and lines without wind in them, are left out.
pub fn read_hours(text: &str, columns: Option<(&str, &str)>) -> Result<WindHours, String> {
    let text = text.trim_start_matches('\u{feff}');
    let find = |cells: &[&str], given: Option<&str>, direction: bool| -> Option<usize> {
        match given {
            Some(g) => cells.iter().position(|c| c.eq_ignore_ascii_case(g) || crate::table::split_header(c).0.eq_ignore_ascii_case(g)),
            None => cells.iter().enumerate().filter_map(|(i, c)| fits(c, direction).map(|f| (f, i))).min().map(|(_, i)| i),
        }
    };
    let header = text.lines().enumerate().find_map(|(n, line)| {
        let line = line.trim_start_matches(['#', ' ']);
        [';', '\t', ','].into_iter().find_map(|d| {
            let cells = split(line, d);
            let (s, w) = (find(&cells, columns.map(|c| c.0), false)?, find(&cells, columns.map(|c| c.1), true)?);
            (s != w).then(|| (n, d, s, w, cells.len(), cells[s].to_string(), cells[w].to_string(), cells.iter().any(|c| c.eq_ignore_ascii_case("yyyymmdd"))))
        })
    });
    let Some((at, delimiter, speed, from, width, speed_column, direction_column, knmi)) = header else {
        return Err(match columns {
            Some((s, d)) => format!("no line of the file names the columns \"{s}\" and \"{d}\""),
            None => "no line of the file names a column for the wind's speed and one for its direction: say which they are".into(),
        });
    };
    // KNMI counts in tenths of a metre per second, 0 is calm and 990 a wind that changes about
    let unit = if knmi { 0.1 } else { speed_unit(&speed_column).ok_or_else(|| format!("column \"{speed_column}\": its unit is not one of m/s, km/h, knots and mph"))? };
    let number = |c: &str| if delimiter == ',' { c.parse::<f64>().ok() } else { c.replace(',', ".").parse::<f64>().ok() }.filter(|v| v.is_finite());
    let (mut hours, mut left_out) = (vec![], 0);
    for line in text.lines().skip(at + 1).filter(|l| !l.trim().is_empty() && !l.trim_start().starts_with('#')) {
        let cells = split(line, delimiter);
        let hour = (cells.len() == width).then(|| number(cells[speed])).flatten().filter(|s| *s >= 0.0).and_then(|s| {
            let s = s * unit;
            let from = number(cells[from]);
            match from {
                _ if s == 0.0 => Some(WindHour { speed: 0.0, from: None }),
                Some(d) if knmi && (d == 0.0 || d == 990.0) => Some(WindHour { speed: s, from: None }),
                Some(d) if (0.0..=360.0).contains(&d) => Some(WindHour { speed: s, from: Some(d) }),
                _ => None,
            }
        });
        match hour {
            Some(h) => hours.push(h),
            None => left_out += 1,
        }
    }
    if hours.is_empty() {
        return Err(format!("no line under the header has a number in \"{speed_column}\" and one from 0 to 360 in \"{direction_column}\""));
    }
    Ok(WindHours { hours, left_out, speed_column, direction_column })
}

/// The Weibull scale (m/s) and shape of `speeds` as the European Wind Atlas fits them (Troen & Petersen 1989):
/// the mean of the speed's cube and the share of the hours above the mean speed are those measured, so the
/// strong winds count most.
pub fn weibull(speeds: &[f64]) -> Option<(f64, f64)> {
    let n = speeds.len() as f64;
    let mean = speeds.iter().sum::<f64>() / n;
    let cube = speeds.iter().map(|u| u.powi(3)).sum::<f64>() / n;
    let above = speeds.iter().filter(|u| **u > mean).count() as f64 / n;
    if !(mean > 0.0 && above > 0.0 && above < 1.0) {
        return None;
    }
    let scale = |k: f64| (cube / gamma(1.0 + 3.0 / k)).cbrt();
    let share = |k: f64| (-(mean / scale(k)).powf(k)).exp();
    let (mut lo, mut hi) = (0.6, 9.0);
    if share(lo) > above || share(hi) < above {
        return None;
    }
    for _ in 0..60 {
        let k = 0.5 * (lo + hi);
        if share(k) < above {
            lo = k;
        } else {
            hi = k;
        }
    }
    let k = 0.5 * (lo + hi);
    Some((scale(k), k))
}

/// The fewest hours a direction's own Weibull shape is found from: with fewer it takes the shape of the whole.
const FEW: usize = 100;

impl WindClimate {
    /// The climate of `n` directions from measured hours. Hours with a wind from no one direction are left out of
    /// the directions, which share their time.
    pub fn from_hours(place: String, hours: &[WindHour], n: usize) -> Result<WindClimate, String> {
        if !(4..=36).contains(&n) {
            return Err(format!("{n} directions: between 4 and 36 are used, usually 12"));
        }
        let mut sectors = vec![vec![]; n];
        let (mut calm, mut any) = (0usize, 0usize);
        for h in hours {
            match h.from {
                Some(d) => sectors[(d * n as f64 / 360.0).round() as usize % n].push(h.speed),
                None if h.speed == 0.0 => calm += 1,
                None => any += 1,
            }
        }
        let of_directions = hours.len() - calm - any;
        let all: Vec<f64> = sectors.iter().flatten().copied().collect();
        let Some((_, shape)) = weibull(&all) else {
            return Err("the hours have too little wind to say how it blows".into());
        };
        let calm = 100.0 * calm as f64 / hours.len() as f64;
        let sectors = bearings(n)
            .into_iter()
            .zip(&sectors)
            .map(|(from, u)| {
                let percent = (100.0 - calm) * u.len() as f64 / of_directions as f64;
                let mean = u.iter().sum::<f64>() / u.len().max(1) as f64;
                let (scale, shape) = (u.len() >= FEW).then(|| weibull(u)).flatten().unwrap_or((mean / gamma(1.0 + 1.0 / shape), shape));
                WindSector { from, percent, scale, shape }
            })
            .collect();
        Ok(WindClimate { place, height: station_height(), roughness_length: open_land(), calm, sectors })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sector(from: f64, percent: f64, scale: f64, shape: f64) -> WindSector {
        WindSector { from, percent, scale, shape }
    }

    fn climate(sectors: Vec<WindSector>) -> WindClimate {
        WindClimate { place: "Test".into(), height: 10.0, roughness_length: 0.03, calm: 0.0, sectors }
    }

    #[test]
    fn the_share_of_the_time_adds_up_over_the_directions() {
        let c = climate(vec![sector(0.0, 25.0, 4.0, 2.0), sector(180.0, 75.0, 8.0, 1.8)]);
        // half the wind when it comes from the north, a tenth more than it when from the south
        let there = |from: f64| if from == 0.0 { 0.5 } else { 1.1 };
        let want = 0.25 * (-(5.0f64 / 2.0).powf(2.0)).exp() + 0.75 * (-(5.0f64 / 8.8).powf(1.8)).exp();
        assert!((c.above(5.0, there) - want).abs() < 1e-15);
        assert_eq!(c.above(0.0, there), 1.0);
        assert_eq!(c.above(5.0, |_| 0.0), 0.0, "no wind behind a wall");
        // Rayleigh's distribution: the mean is √π/2 of the scale
        let c = climate(vec![sector(0.0, 100.0, 6.0, 2.0)]);
        assert!((c.mean() - 3.0 * std::f64::consts::PI.sqrt()).abs() < 1e-12);
        // a tenth of the time calm: a tenth less wind and as much less of the time above
        let calm = WindClimate { calm: 10.0, sectors: vec![sector(0.0, 90.0, 6.0, 2.0)], ..c.clone() };
        assert!((calm.mean() / c.mean() - 0.9).abs() < 1e-12);
        assert!((calm.above(5.0, |_| 1.0) / c.above(5.0, |_| 1.0) - 0.9).abs() < 1e-12);
    }

    #[test]
    fn the_wind_over_the_site_follows_its_ground() {
        let station = climate(vec![sector(0.0, 100.0, 5.0, 2.0)]);
        let same = WindProfile { reference_height: 10.0, roughness_length: 0.03, ground: None, gusts: None };
        assert!((station.at_site(&same) - 1.0).abs() < 1e-12);
        // over a town at 10 m: EN 1991-1-4 has c_r = 0.19 (z0/0.05)^0.07 ln(z/z0), 0.669 over a town (z0 0.5 m)
        // and 1.065 over grass land (0.03 m)
        let town = WindProfile { roughness_length: 0.5, ..same };
        assert!((station.at_site(&town) / (0.669 / 1.065) - 1.0).abs() < 0.02, "{}", station.at_site(&town));
        // higher up there is more of it, and the ground matters less
        let high = |z0: f64| station.at_site(&WindProfile { reference_height: 60.0, roughness_length: z0, ground: None, gusts: None });
        assert!(high(0.03) > 1.3 && high(0.5) / high(0.03) > 0.75, "{} {}", high(0.03), high(0.5));
    }

    #[test]
    fn a_direction_between_two_runs_lies_between_them() {
        let runs = [1.0, 2.0, 3.0, 4.0];
        assert_eq!(bearings(4), [0.0, 90.0, 180.0, 270.0]);
        assert_eq!(at_bearing(&runs, 90.0), 2.0);
        assert_eq!(at_bearing(&runs, 45.0), 1.5);
        assert_eq!(at_bearing(&runs, 315.0), 2.5, "from the last round to the first");
        assert_eq!(at_bearing(&runs, 360.0), 1.0);
        assert_eq!(at_bearing(&runs, -90.0), 4.0);
    }

    #[test]
    fn a_point_is_judged_by_how_often_and_how_hard_it_blows_there() {
        // one direction all the time, the wind at the point half of that at the station
        let c = climate(vec![sector(270.0, 100.0, 8.0, 2.0)]);
        let p = c.judge(WindStandard::Nen8100, |_| 0.5);
        let above = |u: f64| (-(u / 4.0f64).powi(2)).exp();
        assert!((p.percent - 100.0 * above(5.0)).abs() < 1e-9, "{p:?}");
        assert_eq!((p.class, p.danger), (4, None));
        // passed 5 % of the time: A sqrt(ln 20)
        assert!((p.strong - 4.0 * 20f64.ln().sqrt()).abs() < 1e-6, "{p:?}");
        assert!((p.mean - 4.0 * gamma(1.5)).abs() < 1e-9);
        assert_eq!(c.judge(WindStandard::Lawson, |_| 0.5).class, 2, "between 6 and 8 m/s");
        // no wind reaches it
        let calm = c.judge(WindStandard::LawsonLddc, |_| 0.0);
        assert_eq!((calm.class, calm.danger, calm.percent, calm.strong, calm.mean), (0, None, 0.0, 0.0, 0.0));
        // twice the wind of the station: dangerous
        assert_eq!(c.judge(WindStandard::Nen8100, |_| 2.0).danger, Some(1));
    }

    #[test]
    fn a_gusty_wind_counts_as_the_even_one_that_is_as_hard_to_be_in() {
        // a wind whose gusts are 1.85 times its mean counts as it is, one that swings as much as it blows as 2.4 times that
        assert!((gust_equivalent(4.0, 4.0 * 0.85 / 3.5) - 4.0).abs() < 1e-12);
        assert!((gust_equivalent(1.0, 1.0) - 4.5 / 1.85).abs() < 1e-12);
        // the City of London asks for it, the others go by the mean, and a study can say otherwise
        assert_eq!(WindStandard::ALL.map(WindStandard::counts_gusts), [false, false, true]);
        let counts = |standard, gusts| WindComfort { standard, gusts, ..Default::default() }.counts_gusts();
        assert!(!counts(WindStandard::Nen8100, None) && counts(WindStandard::Nen8100, Some(true)));
        assert!(counts(WindStandard::LawsonLddc, None) && !counts(WindStandard::LawsonLddc, Some(false)));
    }

    #[test]
    fn the_settings_of_a_study_say_what_is_wrong_with_them() {
        let ok = WindComfort::default();
        assert_eq!((ok.problem(), ok.height(), ok.directions), (None, 1.75, 12));
        assert_eq!(WindComfort { standard: WindStandard::Lawson, ..ok.clone() }.height(), 1.5);
        assert_eq!(WindComfort { height: Some(2.0), ..ok.clone() }.height(), 2.0);
        let wrong = [
            (WindComfort { directions: 3, ..ok.clone() }, "4 to 36"),
            (WindComfort { directions: 37, ..ok.clone() }, "4 to 36"),
            (WindComfort { height: Some(0.0), ..ok.clone() }, "above the ground"),
            (WindComfort { height: Some(f64::NAN), ..ok.clone() }, "above the ground"),
            (WindComfort { y_axis: Some(f64::INFINITY), ..ok.clone() }, "y axis"),
            (WindComfort { area: Some([0.0, 0.0, 10.0, 0.0]), ..ok.clone() }, "largest last"),
            (WindComfort { spacing: Some(-1.0), ..ok.clone() }, "above 0 m"),
            (WindComfort { climate: Some(climate(vec![])), ..ok.clone() }, "no directions"),
        ];
        for (w, says) in wrong {
            assert!(w.problem().is_some_and(|p| p.contains(says)), "{w:?}: {:?}", w.problem());
        }
        // as a case file has it: what is not there is as usual
        let j = serde_json::json!({"standard": "lawson", "climate": {"place": "Bergen", "sectors": [{"from": 180.0, "percent": 100.0, "scale": 5.0, "shape": 2.0}]}});
        let w: WindComfort = serde_json::from_value(j).unwrap();
        assert_eq!((w.directions, w.standard, w.climate.as_ref().unwrap().height), (12, WindStandard::Lawson, 10.0));
        assert_eq!(serde_json::from_value::<WindComfort>(serde_json::to_value(&w).unwrap()).unwrap(), w);
    }

    #[test]
    fn the_standards_say_what_their_tables_say() {
        // NEN 8100: classes by the share of the hours above 5 m/s
        let nen = WindStandard::Nen8100;
        let class = |share: f64| nen.classes()[nen.class_of(|u| if u == 5.0 { share } else { panic!() })].name;
        assert_eq!([0.0, 0.0249, 0.025, 0.0499, 0.05, 0.099, 0.10, 0.199, 0.20, 1.0].map(class), ["A", "A", "B", "B", "C", "C", "D", "D", "E", "E"]);
        let danger = |share: f64| nen.danger_of(|_| share).map(|d| nen.dangers()[d].what);
        assert_eq!([0.0004, 0.0005, 0.0029, 0.003].map(danger), [None, Some("Limited risk"), Some("Limited risk"), Some("Dangerous")]);
        // Lawson: by the speed that is passed 5 % of the time
        let passed = |s: WindStandard, u5: f64| s.classes()[s.class_of(|u| if u >= u5 { 0.0499 } else { 0.0501 })].name;
        assert_eq!([3.9, 5.9, 7.9, 9.9, 10.1].map(|u| passed(WindStandard::Lawson, u)), ["A", "B", "C", "D", "E"]);
        assert_eq!([2.4, 3.9, 5.9, 7.9, 8.1].map(|u| passed(WindStandard::LawsonLddc, u)), ["A", "B", "C", "D", "E"]);
        let storms = |u: f64| if u < 18.0 { 0.001 } else { 0.0001 };
        let worst = |s: WindStandard| s.danger_of(storms).map(|d| s.dangers()[d].what);
        assert_eq!(WindStandard::ALL.map(worst), [Some("Limited risk"), Some("Unsafe for the frail and for cyclists"), Some("Unsafe")]);
    }

    #[test]
    fn a_climate_that_cannot_be_used_says_why() {
        let good = climate(vec![sector(0.0, 40.0, 4.0, 2.0), sector(180.0, 60.0, 8.0, 1.8)]);
        assert_eq!(good.problem(), None);
        let bad = |f: fn(&mut WindClimate)| {
            let mut c = good.clone();
            f(&mut c);
            c.problem().unwrap()
        };
        assert!(bad(|c| c.sectors.clear()).contains("no directions"));
        assert!(bad(|c| c.sectors[0].percent = 20.0).contains("80.0 %"));
        assert!(bad(|c| c.sectors[1].from = 360.0).contains("twice"));
        assert!(bad(|c| c.sectors[1].scale = 0.0).contains("scale"));
        assert!(bad(|c| c.sectors[1].shape = 0.1).contains("shape"));
        assert!(bad(|c| c.roughness_length = 0.0).contains("roughness"));
        // a direction the wind never comes from needs no numbers
        let mut c = good.clone();
        c.sectors.push(sector(90.0, 0.0, 0.0, 0.0));
        assert_eq!(c.problem(), None);
        assert_eq!(c.above(5.0, |_| 1.0), good.above(5.0, |_| 1.0));
    }

    /// Speeds spread as a Weibull distribution has them, one for each of `n` equal shares.
    fn spread(scale: f64, shape: f64, n: usize) -> impl Iterator<Item = f64> {
        (0..n).map(move |i| scale * (-(1.0 - (i as f64 + 0.5) / n as f64).ln()).powf(1.0 / shape))
    }

    #[test]
    fn the_fit_finds_the_distribution_the_hours_have() {
        for (scale, shape) in [(3.0, 1.4), (5.5, 2.0), (9.0, 2.6)] {
            let (a, k) = weibull(&spread(scale, shape, 20_000).collect::<Vec<_>>()).unwrap();
            assert!((a / scale - 1.0).abs() < 2e-3 && (k / shape - 1.0).abs() < 5e-3, "{scale} {shape}: {a} {k}");
        }
        assert_eq!(weibull(&[4.0; 50]), None, "a wind that never changes");
        // two directions, a third of the time each, and a third without wind
        let hours: Vec<WindHour> = spread(4.0, 2.0, 1000)
            .map(|speed| WindHour { speed, from: Some(10.0) })
            .chain(spread(8.0, 1.8, 1000).map(|speed| WindHour { speed, from: Some(268.0) }))
            .chain((0..1000).map(|_| WindHour { speed: 0.0, from: None }))
            .collect();
        let c = WindClimate::from_hours("Here".into(), &hours, 12).unwrap();
        assert_eq!(c.problem(), None);
        assert_eq!(c.sectors.len(), 12);
        assert!((c.calm - 100.0 / 3.0).abs() < 1e-9);
        for (i, (scale, shape)) in [(0, (4.0, 2.0)), (9, (8.0, 1.8))] {
            let s = c.sectors[i];
            assert!((s.percent - 100.0 / 3.0).abs() < 1e-9 && (s.scale / scale - 1.0).abs() < 0.01 && (s.shape / shape - 1.0).abs() < 0.02, "{s:?}");
        }
        assert!(c.sectors[1..9].iter().chain(&c.sectors[10..]).all(|s| s.percent == 0.0));
        // the share of the hours above a speed is the one counted
        let counted = hours.iter().filter(|h| h.speed > 6.0).count() as f64 / 3000.0;
        assert!((c.above(6.0, |_| 1.0) - counted).abs() < 0.003);
        assert!(WindClimate::from_hours("Here".into(), &hours, 3).is_err());
    }

    #[test]
    fn the_files_of_weather_services_are_read() {
        let hours = |t: &str| read_hours(t, None).unwrap();
        // seklima.met.no: semicolons, decimal commas, a last line of text
        let norway = "Navn;Stasjon;Tid(norsk normaltid);Middelvind;Høyeste vindkast (timeverdi);Vindretning\nOslo - Blindern;SN18700;01.01.2020 01:00;2,1;4,4;35\nOslo - Blindern;SN18700;01.01.2020 02:00;0,0;1,0;0\nOslo - Blindern;SN18700;01.01.2020 03:00;-;-;-\nData er gyldig per 24.12.2026 (CC BY 4.0), Meteorologisk institutt (MET)\n";
        let h = hours(norway);
        assert_eq!(h.hours, [WindHour { speed: 2.1, from: Some(35.0) }, WindHour { speed: 0.0, from: None }]);
        assert_eq!((h.left_out, h.speed_column.as_str(), h.direction_column.as_str()), (2, "Middelvind", "Vindretning"));
        // Open-Meteo: a block about the place first, kilometres per hour
        let open = "latitude,longitude,elevation,utc_offset_seconds,timezone,timezone_abbreviation\n59.9,10.7,38.0,0,GMT,GMT\n\ntime,wind_speed_10m (km/h),wind_direction_10m (°)\n2020-01-01T00:00,18.0,233\n2020-01-01T01:00,36.0,360\n";
        assert_eq!(hours(open).hours, [WindHour { speed: 5.0, from: Some(233.0) }, WindHour { speed: 10.0, from: Some(360.0) }]);
        // KNMI: a header that is a comment, tenths of a metre per second, 0 for calm and 990 for a wind that changes about
        let knmi = "# BRON: KNMI\n# DD : Windrichting (in graden)\n# STN,YYYYMMDD,   HH,   DD,   FH,   FF,   FX\n\n  260,20200101,    1,  230,   40,   50,   70\n  260,20200101,    2,  990,   10,   10,   20\n  260,20200101,    3,    0,    0,    0,   10\n  260,20200101,    4,  120,     ,   30,   50\n";
        let h = hours(knmi);
        assert_eq!(h.hours, [WindHour { speed: 4.0, from: Some(230.0) }, WindHour { speed: 1.0, from: None }, WindHour { speed: 0.0, from: None }]);
        assert_eq!((h.left_out, h.speed_column.as_str()), (1, "FH"));
        // columns of other names, given
        let own = "t\tU [knots]\tfrom_deg\n0\t10\t90\n";
        assert!(read_hours(own, None).unwrap_err().contains("say which"));
        let h = read_hours(own, Some(("U", "from_deg"))).unwrap();
        assert!((h.hours[0].speed - 5.144_444).abs() < 1e-6 && h.hours[0].from == Some(90.0));
        assert!(read_hours(own, Some(("V", "from_deg"))).unwrap_err().contains("\"V\""));
        assert!(read_hours("wind speed [furlongs],wind direction\n1,2\n", None).unwrap_err().contains("unit"));
    }
}
