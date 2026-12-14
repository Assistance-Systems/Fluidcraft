// SPDX-License-Identifier: AGPL-3.0-or-later
//! Solar loads of a physics: the heat of the sun on the walls ("Solar Load Model" with its
//! solar calculator in Fluent, "Solar Loads" in STAR-CCM+). Where the sun is comes from the
//! date, the local clock time and the place (or is given as a direction), how strong it shines
//! from the ASHRAE clear-sky model (or values you give), and the finite-volume solver traces it
//! over the walls, with the shadows the model's own walls cast, and puts what each wall absorbs
//! into the energy equation of the fluid next to it.
//!
//! * **Where the sun is**: the Astronomical Almanac's low-precision formulas for the Sun
//!   (Michalsky 1988, *The Astronomical Almanac's algorithm for approximate solar position
//!   (1950–2050)*, Solar Energy 40(3), 227–235), within 0.01° in those years. With n the days
//!   from J2000.0 (Julian day, Meeus 1998, *Astronomical Algorithms*, 2nd ed., ch. 7):
//!
//!   ```text
//!   L = 280.460° + 0.9856474° n            mean longitude
//!   g = 357.528° + 0.9856003° n            mean anomaly
//!   λ = L + 1.915° sin g + 0.020° sin 2g   ecliptic longitude
//!   ε = 23.439° − 0.0000004° n             obliquity
//!   α = atan2(cos ε sin λ, cos λ),  δ = asin(sin ε sin λ)
//!   GMST = 18.697374558 h + 24.06570982441908 h n,  H = GMST·15 + longitude − α
//!   sin h = sin δ sin φ + cos δ cos φ cos H
//!   A = atan2(−cos δ sin H, sin δ cos φ − cos δ sin φ cos H)   (from north, towards east)
//!   ```
//!
//!   with the refraction of the air lifting the sun near the horizon by
//!   R = 1.02′ / tan(h + 10.3/(h + 5.11)) (Sæmundsson 1986, Sky & Telescope 72, 70; Meeus 1998
//!   eq. 16.4) and the equation of time 4 min/° (L − α). Checked against the worked example of
//!   NREL's Solar Position Algorithm (Reda & Andreas 2004, *Solar position algorithm for solar
//!   radiation applications*, Solar Energy 76(5), 577–589; NREL/TP-560-34302, rev. 2008) and
//!   Meeus's Example 25.a. NOAA's solar calculator uses the same kind of formulas (NOAA Global
//!   Monitoring Laboratory, *General Solar Position Calculations*, after Spencer 1971, *Fourier
//!   series representation of the position of the sun*, Search 2(5), 172).
//!
//! * **How strong it shines**: the ASHRAE clear-sky model (ASHRAE Handbook—Fundamentals,
//!   ch. 14 *Climatic Design Information*, 2009 and, revised, 2013 to 2021; Gueymard &
//!   Thevenard 2009, *Monthly average clear-sky broadband irradiance database for worldwide
//!   solar heat gain and building cooling load calculations*, Solar Energy 83(11), 1998–2018),
//!   from the place's beam and diffuse optical depths τ_b and τ_d of the month (the Handbook's
//!   climatic design tables list them for each weather station):
//!
//!   ```text
//!   E_bn = E₀ exp(−τ_b m^ab),   E_dh = E₀ exp(−τ_d m^ad)
//!   E₀ = 1367 W/m² (1 + 0.033 cos(360° (n_day − 3)/365))
//!   m = 1 / (sin β + 0.50572 (6.07995 + β)^−1.6364)        (β in degrees; Kasten & Young 1989)
//!   2013: ab = 1.454 − 0.406 τ_b − 0.268 τ_d + 0.021 τ_b τ_d
//!         ad = 0.507 + 0.205 τ_b − 0.080 τ_d − 0.190 τ_b τ_d
//!   2009: ab = 1.219 − 0.043 τ_b − 0.151 τ_d − 0.204 τ_b τ_d
//!         ad = 0.202 + 0.852 τ_b − 0.007 τ_d − 0.357 τ_b τ_d
//!   ```
//!
//!   (Kasten & Young 1989, *Revised optical air mass tables and approximation formula*,
//!   Applied Optics 28(22), 4735–4738.) The defaults, τ_b = 0.515 and τ_d = 2.065, are July at
//!   Atlanta (Hartsfield-Jackson, WMO 722190) in the 2021 Handbook's tables, which give for them
//!   E_bn = 248 and E_dh = 53 Btu/(h·ft²) at solar noon (782 and 167 W/m²). The sunshine factor
//!   scales the clear sky down for clouds, as Fluent's does ("a linear reduction factor for the
//!   computed incident load", ANSYS FLUENT 12.0 User's Guide §13.3.9).
//!
//! * **On a surface** of unit normal n, with the sun's direction s, up u and the ground's
//!   reflectance ρ_g (0.2): the direct sun E_bn (n·s) where the surface sees the sun, the sky's
//!   diffuse light isotropic, E_dh (1 + n·u)/2, and the ground's reflection ρ_g E_th (1 − n·u)/2
//!   with E_th = E_bn sin β + E_dh on the ground (Liu & Jordan 1963, *The long-term average
//!   performance of flat-plate solar-energy collectors*, Solar Energy 7(2), 53–74; Duffie &
//!   Beckman 2013, *Solar Engineering of Thermal Processes*, 4th ed., §2.15–2.16). The wall
//!   absorbs the fraction α of it (its solar absorptivity) and glazing lets the fraction τ
//!   through.

use crate::issue::{Issue, NodePath};
use crate::resolved::{Input, Resolved};
use crate::setup::{BoundaryKind, Continuum, Setup, ThermalBc};
use serde::{Deserialize, Serialize};
use serde_json::json;

/// The solar constant, W/m² (ASHRAE Handbook—Fundamentals, ch. 14).
pub const SOLAR_CONSTANT: f64 = 1367.0;
/// Beam optical depth of the default clear sky (Atlanta, July: ASHRAE 2021 climatic data).
pub const TAU_B: f64 = 0.515;
/// Diffuse optical depth of the default clear sky (Atlanta, July: ASHRAE 2021 climatic data).
pub const TAU_D: f64 = 2.065;
/// Reflectance of the ground around the model (Fluent's default; grass and soil, Duffie &
/// Beckman 2013 §2.16).
pub const GROUND_REFLECTANCE: f64 = 0.2;
/// The model's north by default: +Y.
pub const DEFAULT_NORTH: [f64; 3] = [0.0, 1.0, 0.0];
/// Irradiance in W/m² per Btu/(h·ft²).
pub const W_PER_BTU_H_FT2: f64 = 3.154_591;

fn one() -> f64 {
    1.0
}
fn yes() -> bool {
    true
}
fn tau_b() -> f64 {
    TAU_B
}
fn tau_d() -> f64 {
    TAU_D
}
fn ground() -> f64 {
    GROUND_REFLECTANCE
}
fn north() -> [f64; 3] {
    DEFAULT_NORTH
}

/// A place you can pick instead of typing its latitude, longitude and time zone (standard
/// time; add an hour to the offset for summer time).
#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub struct City {
    pub name: &'static str,
    /// Degrees north (negative: south).
    pub latitude: f64,
    /// Degrees east (negative: west).
    pub longitude: f64,
    /// Hours ahead of UTC in standard (winter) time.
    pub utc_offset: f64,
}

const fn city(name: &'static str, latitude: f64, longitude: f64, utc_offset: f64) -> City {
    City {
        name,
        latitude,
        longitude,
        utc_offset,
    }
}

/// The cities to pick from (city centres; Atlanta is the airport station of ASHRAE's tables,
/// Golden the site of NREL's worked example).
pub const CITIES: &[City] = &[
    city("Oslo", 59.913, 10.739, 1.0),
    city("Bergen", 60.393, 5.324, 1.0),
    city("Trondheim", 63.430, 10.395, 1.0),
    city("Stockholm", 59.329, 18.069, 1.0),
    city("Copenhagen", 55.676, 12.568, 1.0),
    city("Helsinki", 60.170, 24.938, 2.0),
    city("Reykjavik", 64.147, -21.942, 0.0),
    city("London", 51.507, -0.128, 0.0),
    city("Paris", 48.857, 2.352, 1.0),
    city("Berlin", 52.520, 13.405, 1.0),
    city("Munich", 48.137, 11.576, 1.0),
    city("Amsterdam", 52.368, 4.904, 1.0),
    city("Madrid", 40.417, -3.704, 1.0),
    city("Rome", 41.903, 12.496, 1.0),
    city("Athens", 37.984, 23.728, 2.0),
    city("Istanbul", 41.008, 28.978, 3.0),
    city("Cairo", 30.044, 31.236, 2.0),
    city("Dubai", 25.205, 55.271, 4.0),
    city("Riyadh", 24.713, 46.675, 3.0),
    city("Nairobi", -1.292, 36.822, 3.0),
    city("Johannesburg", -26.204, 28.047, 2.0),
    city("Mumbai", 19.076, 72.878, 5.5),
    city("Delhi", 28.614, 77.209, 5.5),
    city("Singapore", 1.352, 103.820, 8.0),
    city("Beijing", 39.904, 116.407, 8.0),
    city("Shanghai", 31.230, 121.474, 8.0),
    city("Hong Kong", 22.320, 114.169, 8.0),
    city("Seoul", 37.567, 126.978, 9.0),
    city("Tokyo", 35.676, 139.650, 9.0),
    city("Sydney", -33.869, 151.209, 10.0),
    city("Melbourne", -37.814, 144.963, 10.0),
    city("Perth", -31.950, 115.860, 8.0),
    city("Auckland", -36.848, 174.763, 12.0),
    city("New York", 40.713, -74.006, -5.0),
    city("Boston", 42.360, -71.059, -5.0),
    city("Washington", 38.907, -77.037, -5.0),
    city("Atlanta", 33.630, -84.442, -5.0),
    city("Chicago", 41.878, -87.630, -6.0),
    city("Houston", 29.760, -95.370, -6.0),
    city("Denver", 39.739, -104.990, -7.0),
    city("Golden", 39.742476, -105.1786, -7.0),
    city("Phoenix", 33.448, -112.074, -7.0),
    city("Los Angeles", 34.052, -118.244, -8.0),
    city("San Francisco", 37.775, -122.419, -8.0),
    city("Seattle", 47.606, -122.332, -8.0),
    city("Vancouver", 49.283, -123.121, -8.0),
    city("Toronto", 43.653, -79.383, -5.0),
    city("Mexico City", 19.433, -99.133, -6.0),
    city("Sao Paulo", -23.551, -46.633, -3.0),
    city("Buenos Aires", -34.604, -58.382, -3.0),
];

/// A city by name (case and accents of the list's spelling aside).
pub fn find_city(name: &str) -> Option<&'static City> {
    let key = |s: &str| s.to_lowercase().replace('ã', "a").replace(['-', '_'], " ");
    CITIES.iter().find(|c| key(c.name) == key(name.trim()))
}

/// Where the sun is.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", tag = "type")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum SunPosition {
    /// From the date, the local clock time and the place (the solar calculator).
    Calendar {
        year: i32,
        /// 1 to 12.
        month: u32,
        /// Day of the month.
        day: u32,
        /// Local clock time in hours, 13.5 for 13:30.
        hour: f64,
        /// Hours the local clock is ahead of UTC: +1 for Oslo in winter, +2 in summer, −5 for
        /// New York in winter.
        utc_offset: f64,
        /// Degrees north (negative: south).
        latitude: f64,
        /// Degrees east (negative: west).
        longitude: f64,
        /// The city the place was picked from, if it was.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        city: Option<String>,
    },
    /// A direction you give: towards the sun, in the model's axes.
    Direction { towards_sun: [f64; 3] },
}

impl Default for SunPosition {
    /// Atlanta at noon on 21 July, the place and month of the default clear sky.
    fn default() -> Self {
        SunPosition::Calendar {
            year: 2026,
            month: 7,
            day: 21,
            hour: 12.0,
            utc_offset: -5.0,
            latitude: 33.630,
            longitude: -84.442,
            city: Some("Atlanta".into()),
        }
    }
}

/// Which coefficients of the ASHRAE clear-sky model: the 2013 revision (also in the 2017 and
/// 2021 Handbooks) or the 2009 original. Use the ones of the Handbook your τ values come from.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum ClearSkyModel {
    #[default]
    Ashrae2013,
    Ashrae2009,
}

impl ClearSkyModel {
    pub fn label(self) -> &'static str {
        match self {
            ClearSkyModel::Ashrae2013 => "ASHRAE 2013",
            ClearSkyModel::Ashrae2009 => "ASHRAE 2009",
        }
    }
}

/// How strong the sun shines.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", tag = "type")]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub enum Irradiance {
    /// The ASHRAE clear-sky model, from the beam and diffuse optical depths of the place and
    /// month (the Handbook's climatic design tables).
    ClearSky {
        #[serde(default)]
        model: ClearSkyModel,
        /// Beam optical depth τ_b.
        #[serde(default = "tau_b")]
        tau_b: f64,
        /// Diffuse optical depth τ_d.
        #[serde(default = "tau_d")]
        tau_d: f64,
    },
    /// Values you give (measured, or from a weather file): the direct normal irradiance (DNI)
    /// and the diffuse horizontal irradiance (DHI), W/m².
    Fixed {
        direct_normal: f64,
        diffuse_horizontal: f64,
    },
}

impl Default for Irradiance {
    fn default() -> Self {
        Irradiance::ClearSky {
            model: ClearSkyModel::default(),
            tau_b: TAU_B,
            tau_d: TAU_D,
        }
    }
}

/// The solar load of a physics. A whole object sent to `solar.set` replaces the settings;
/// parts left out take their defaults.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct SolarLoad {
    /// Where the sun is (by default Atlanta at noon on 21 July: set your place and time).
    #[serde(default)]
    pub sun: SunPosition,
    /// How strong it shines (by default the ASHRAE 2013 clear sky of the default place).
    #[serde(default)]
    pub irradiance: Irradiance,
    /// The share of the clear-sky sunshine that comes through the clouds, 0 to 1 (1: a clear
    /// sky; Fluent's sunshine factor). Values you give are taken as they are.
    #[serde(default = "one")]
    pub sunshine: f64,
    /// North in the model's axes (+Y by default); only its horizontal part counts.
    #[serde(default = "north")]
    pub north: [f64; 3],
    /// Up in the model's axes (None: against gravity, or +Z without gravity).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub up: Option<[f64; 3]>,
    /// The share of the sunshine the ground around the model reflects (0.2).
    #[serde(default = "ground")]
    pub ground_reflectance: f64,
    /// The model's own walls cast shadows (on by default; off: every wall facing the sun gets
    /// it, and every one facing the sky the sky's light).
    #[serde(default = "yes")]
    pub shading: bool,
    /// In a transient run the sun moves on with the run's time from the time set (on by
    /// default, as in Fluent; off: it stays where it is at the time set).
    #[serde(default = "yes")]
    pub follow_run_time: bool,
}

impl Default for SolarLoad {
    fn default() -> Self {
        SolarLoad {
            sun: SunPosition::default(),
            irradiance: Irradiance::default(),
            sunshine: 1.0,
            north: DEFAULT_NORTH,
            up: None,
            ground_reflectance: GROUND_REFLECTANCE,
            shading: true,
            follow_run_time: true,
        }
    }
}

/// What a wall does with the sunshine that reaches it.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct SurfaceSolar {
    /// The share of the sunshine it absorbs, 0 to 1 (solar absorptivity; 1, a black wall, when
    /// not given). Concrete about 0.60, red brick 0.63, white acrylic paint 0.26, black paint
    /// 0.98, polished aluminium 0.09 (Incropera et al. 2007, Table A.12).
    #[serde(default = "one")]
    pub absorptivity: f64,
    /// The share it lets through, 0 to 1 (solar transmissivity of glazing; 0: opaque). 3 mm
    /// float glass about 0.79 (Incropera et al. 2007, Table A.12).
    #[serde(default)]
    pub transmissivity: f64,
}

impl Default for SurfaceSolar {
    fn default() -> Self {
        SurfaceSolar {
            absorptivity: 1.0,
            transmissivity: 0.0,
        }
    }
}

impl SurfaceSolar {
    /// What is wrong with the values, if anything.
    pub fn problem(&self) -> Option<String> {
        let share = |v: f64| v.is_finite() && (0.0..=1.0).contains(&v);
        if !share(self.absorptivity) {
            return Some(format!(
                "the solar absorptivity must be between 0 and 1 (it is {})",
                self.absorptivity
            ));
        }
        if !share(self.transmissivity) {
            return Some(format!(
                "the solar transmissivity must be between 0 and 1 (it is {})",
                self.transmissivity
            ));
        }
        if self.absorptivity + self.transmissivity > 1.0 + 1e-9 {
            return Some(format!(
                "a surface cannot absorb {} and let {} through: the two add up to at most 1 (the rest is reflected)",
                self.absorptivity, self.transmissivity
            ));
        }
        None
    }
}

/// Where the sun is in the sky at a moment, with what the calendar gives with it.
#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub struct SunAt {
    /// Height above the horizon, degrees, with the air's refraction.
    pub elevation: f64,
    /// Compass direction, degrees from north towards east (180: south).
    pub azimuth: f64,
    /// Declination, degrees.
    pub declination: f64,
    /// Right ascension, degrees.
    pub right_ascension: f64,
    /// Hour angle, degrees: negative before solar noon.
    pub hour_angle: f64,
    /// Equation of time, minutes: apparent minus mean solar time.
    pub equation_of_time: f64,
    /// Day of the year, 1 to 366.
    pub day_of_year: u32,
}

/// Julian day of a Gregorian calendar date at `hours` UT (hours may run past 24 or below 0)
/// (Meeus 1998, ch. 7).
pub fn julian_day(year: i32, month: u32, day: u32, hours: f64) -> f64 {
    let (mut y, mut m) = (year as f64, month as f64);
    if month <= 2 {
        y -= 1.0;
        m += 12.0;
    }
    let a = (y / 100.0).floor();
    let b = 2.0 - a + (a / 4.0).floor();
    (365.25 * (y + 4716.0)).floor() + (30.6001 * (m + 1.0)).floor() + day as f64 + b - 1524.5
        + hours / 24.0
}

/// The calendar date and the hours of the day of Julian day `jd` (Meeus 1998, ch. 7).
pub fn calendar_date(jd: f64) -> (i32, u32, u32, f64) {
    let z = (jd + 0.5).floor();
    let f = jd + 0.5 - z;
    let alpha = ((z - 1_867_216.25) / 36_524.25).floor();
    let a = z + 1.0 + alpha - (alpha / 4.0).floor();
    let b = a + 1524.0;
    let c = ((b - 122.1) / 365.25).floor();
    let d = (365.25 * c).floor();
    let e = ((b - d) / 30.6001).floor();
    let day = b - d - (30.6001 * e).floor();
    let month = if e < 14.0 { e - 1.0 } else { e - 13.0 };
    let year = if month > 2.0 { c - 4716.0 } else { c - 4715.0 };
    (year as i32, month as u32, day as u32, f * 24.0)
}

fn leap(year: i32) -> bool {
    (year % 4 == 0 && year % 100 != 0) || year % 400 == 0
}

/// The days of a month (0 for a month that is not 1 to 12).
pub fn days_in_month(year: i32, month: u32) -> u32 {
    match month {
        1 | 3 | 5 | 7 | 8 | 10 | 12 => 31,
        4 | 6 | 9 | 11 => 30,
        2 if leap(year) => 29,
        2 => 28,
        _ => 0,
    }
}

/// The day of the year, 1 on 1 January.
pub fn day_of_year(year: i32, month: u32, day: u32) -> u32 {
    (1..month).map(|m| days_in_month(year, m)).sum::<u32>() + day
}

/// The Sun's right ascension and declination (degrees) and the equation of time (minutes) at
/// Julian day `jd` (the Astronomical Almanac's low-precision formulas, Michalsky 1988).
pub fn solar_coordinates(jd: f64) -> (f64, f64, f64) {
    let n = jd - 2_451_545.0;
    let l = (280.460 + 0.985_647_4 * n).rem_euclid(360.0);
    let g = (357.528 + 0.985_600_3 * n).rem_euclid(360.0).to_radians();
    let lambda = (l + 1.915 * g.sin() + 0.020 * (2.0 * g).sin()).to_radians();
    let eps = (23.439 - 0.000_000_4 * n).to_radians();
    let ra = (eps.cos() * lambda.sin())
        .atan2(lambda.cos())
        .to_degrees()
        .rem_euclid(360.0);
    let dec = (eps.sin() * lambda.sin()).asin().to_degrees();
    let eot = 4.0 * ((l - ra + 540.0).rem_euclid(360.0) - 180.0);
    (ra, dec, eot)
}

/// The lift of the air's refraction at true elevation `h`, degrees (Sæmundsson 1986; none
/// below −1°).
pub fn refraction(h: f64) -> f64 {
    if h < -1.0 {
        return 0.0;
    }
    1.02 / (h + 10.3 / (h + 5.11)).to_radians().tan() / 60.0
}

/// Where the sun is at local clock time `hour` (hours) on a date, `utc_offset` hours ahead of
/// UTC, at `latitude` degrees north and `longitude` degrees east.
pub fn sun_at(
    year: i32,
    month: u32,
    day: u32,
    hour: f64,
    utc_offset: f64,
    latitude: f64,
    longitude: f64,
) -> SunAt {
    let jd = julian_day(year, month, day, hour - utc_offset);
    let (ra, dec, eot) = solar_coordinates(jd);
    let n = jd - 2_451_545.0;
    let gmst = (18.697_374_558 + 24.065_709_824_419_08 * n).rem_euclid(24.0);
    let ha = ((gmst * 15.0 + longitude - ra) + 540.0).rem_euclid(360.0) - 180.0;
    let (h_r, d_r, p_r) = (ha.to_radians(), dec.to_radians(), latitude.to_radians());
    let sin_h = d_r.sin() * p_r.sin() + d_r.cos() * p_r.cos() * h_r.cos();
    let h = sin_h.clamp(-1.0, 1.0).asin().to_degrees();
    let azimuth = (-d_r.cos() * h_r.sin())
        .atan2(d_r.sin() * p_r.cos() - d_r.cos() * p_r.sin() * h_r.cos())
        .to_degrees()
        .rem_euclid(360.0);
    // the local date of the moment, for the distance to the sun
    let (y, m, d, _) = calendar_date(julian_day(year, month, day, hour));
    SunAt {
        elevation: h + refraction(h),
        azimuth,
        declination: dec,
        right_ascension: ra,
        hour_angle: ha,
        equation_of_time: eot,
        day_of_year: day_of_year(y, m, d),
    }
}

/// Solar noon, sunrise and sunset of a day, local clock hours (sunrise and sunset None in the
/// polar day or night): the moments the sun's centre is 0.833° below the horizon (refraction
/// and the sun's radius), from the declination and equation of time at noon.
pub fn sun_times(
    year: i32,
    month: u32,
    day: u32,
    utc_offset: f64,
    latitude: f64,
    longitude: f64,
) -> (f64, Option<(f64, f64)>) {
    let mut noon = 12.0 - longitude / 15.0 + utc_offset;
    let mut dec = 0.0;
    for _ in 0..3 {
        let (_, d, eot) = solar_coordinates(julian_day(year, month, day, noon - utc_offset));
        noon = 12.0 - eot / 60.0 - longitude / 15.0 + utc_offset;
        dec = d;
    }
    let (d, p) = (dec.to_radians(), latitude.to_radians());
    let c = ((-0.833f64).to_radians().sin() - p.sin() * d.sin()) / (p.cos() * d.cos());
    let times = (c.abs() <= 1.0).then(|| {
        let h0 = c.acos().to_degrees() / 15.0;
        (noon - h0, noon + h0)
    });
    (noon, times)
}

/// The relative optical air mass at elevation `beta` degrees (Kasten & Young 1989).
pub fn air_mass(beta: f64) -> f64 {
    1.0 / (beta.to_radians().sin() + 0.505_72 * (6.079_95 + beta).powf(-1.6364))
}

/// The sun's irradiance outside the atmosphere on day `n` of the year, W/m² (the mean, the
/// solar constant, without a day).
pub fn extraterrestrial(day: Option<u32>) -> f64 {
    match day {
        Some(n) => {
            SOLAR_CONSTANT * (1.0 + 0.033 * (360.0 * (n as f64 - 3.0) / 365.0).to_radians().cos())
        }
        None => SOLAR_CONSTANT,
    }
}

/// The ASHRAE clear sky: the beam normal and diffuse horizontal irradiance, W/m², with the
/// sun `beta` degrees above the horizon (none below it).
pub fn clear_sky(
    model: ClearSkyModel,
    tau_b: f64,
    tau_d: f64,
    beta: f64,
    day: Option<u32>,
) -> (f64, f64) {
    if beta <= 0.0 {
        return (0.0, 0.0);
    }
    let (ab, ad) = match model {
        ClearSkyModel::Ashrae2013 => (
            1.454 - 0.406 * tau_b - 0.268 * tau_d + 0.021 * tau_b * tau_d,
            0.507 + 0.205 * tau_b - 0.080 * tau_d - 0.190 * tau_b * tau_d,
        ),
        ClearSkyModel::Ashrae2009 => (
            1.219 - 0.043 * tau_b - 0.151 * tau_d - 0.204 * tau_b * tau_d,
            0.202 + 0.852 * tau_b - 0.007 * tau_d - 0.357 * tau_b * tau_d,
        ),
    };
    let m = air_mass(beta);
    let e0 = extraterrestrial(day);
    (
        e0 * (-tau_b * m.powf(ab)).exp(),
        e0 * (-tau_d * m.powf(ad)).exp(),
    )
}

fn unit(v: [f64; 3]) -> Option<[f64; 3]> {
    let l = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    (l.is_finite() && l > 1e-12).then(|| [v[0] / l, v[1] / l, v[2] / l])
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// The model's horizontal north and east (unit vectors) with up `up`: None when north is
/// along up or either is zero.
pub fn compass(up: [f64; 3], north: [f64; 3]) -> Option<([f64; 3], [f64; 3])> {
    let u = unit(up)?;
    let k = dot(north, u);
    let n = unit([
        north[0] - k * u[0],
        north[1] - k * u[1],
        north[2] - k * u[2],
    ])?;
    // a north barely off up has no horizontal direction to speak of
    if dot(unit(north)?, u).abs() > 0.999 {
        return None;
    }
    Some((n, cross(n, u)))
}

/// The unit vector towards the sun in the model's axes, from its elevation and azimuth
/// (degrees, from north towards east).
pub fn towards_sun(
    elevation: f64,
    azimuth: f64,
    up: [f64; 3],
    north: [f64; 3],
) -> Option<[f64; 3]> {
    let u = unit(up)?;
    let (n, e) = compass(u, north)?;
    let (h, a) = (elevation.to_radians(), azimuth.to_radians());
    let (ch, sh) = (h.cos(), h.sin());
    Some([0, 1, 2].map(|k| ch * (a.cos() * n[k] + a.sin() * e[k]) + sh * u[k]))
}

/// The elevation and azimuth (degrees) of a direction in the model's axes.
pub fn elevation_azimuth(towards: [f64; 3], up: [f64; 3], north: [f64; 3]) -> Option<(f64, f64)> {
    let s = unit(towards)?;
    let u = unit(up)?;
    let (n, e) = compass(u, north)?;
    let h = dot(s, u).clamp(-1.0, 1.0).asin().to_degrees();
    let a = dot(s, e).atan2(dot(s, n)).to_degrees().rem_euclid(360.0);
    Some((h, a))
}

/// The sun and its sunshine at one moment, in the model's axes.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct SolarState {
    /// Unit vector towards the sun.
    pub towards: [f64; 3],
    /// Degrees above the horizon (with refraction for a calendar sun).
    pub elevation: f64,
    /// Degrees from north towards east.
    pub azimuth: f64,
    /// Direct normal irradiance, W/m² (none with the sun below the horizon).
    pub direct_normal: f64,
    /// Diffuse horizontal irradiance, W/m².
    pub diffuse_horizontal: f64,
    /// The local date and clock time of the moment, for a calendar sun.
    pub when: Option<String>,
    /// The sky's model, for the notes.
    pub source: String,
}

const MONTHS: [&str; 12] = [
    "January",
    "February",
    "March",
    "April",
    "May",
    "June",
    "July",
    "August",
    "September",
    "October",
    "November",
    "December",
];

/// A local clock time in hours as hh:mm.
pub fn clock(hour: f64) -> String {
    let m = (hour * 60.0).round() as i64;
    format!(
        "{:02}:{:02}",
        m.div_euclid(60).rem_euclid(24),
        m.rem_euclid(60)
    )
}

/// A UTC offset as UTC+1, UTC−5, UTC+5:30.
pub fn utc_label(offset: f64) -> String {
    let m = (offset * 60.0).round() as i64;
    let sign = if m < 0 { "−" } else { "+" };
    let (h, mm) = (m.abs() / 60, m.abs() % 60);
    if mm == 0 {
        format!("UTC{sign}{h}")
    } else {
        format!("UTC{sign}{h}:{mm:02}")
    }
}

impl SolarLoad {
    /// What is wrong with the settings, if anything.
    pub fn problem(&self) -> Option<String> {
        let finite = |v: &[f64]| v.iter().all(|x| x.is_finite());
        if !(self.sunshine.is_finite() && (0.0..=1.0).contains(&self.sunshine)) {
            return Some(format!("the sunshine factor is the share of the clear-sky sunshine that comes through, between 0 and 1 (it is {})", self.sunshine));
        }
        if !(self.ground_reflectance.is_finite() && (0.0..=1.0).contains(&self.ground_reflectance))
        {
            return Some(format!(
                "the ground reflectance must be between 0 and 1 (it is {})",
                self.ground_reflectance
            ));
        }
        if !finite(&self.north) || unit(self.north).is_none() {
            return Some(
                "north must be a direction in the model's axes, such as [0, 1, 0] for +Y".into(),
            );
        }
        if let Some(u) = self.up {
            if !finite(&u) || unit(u).is_none() {
                return Some(
                    "up must be a direction in the model's axes, such as [0, 0, 1] for +Z".into(),
                );
            }
        }
        match &self.sun {
            SunPosition::Calendar {
                year,
                month,
                day,
                hour,
                utc_offset,
                latitude,
                longitude,
                ..
            } => {
                if !(1900..=2100).contains(year) {
                    return Some(format!(
                        "the year must be between 1900 and 2100 (it is {year})"
                    ));
                }
                if !(1..=12).contains(month) {
                    return Some(format!("the month must be 1 to 12 (it is {month})"));
                }
                if *day < 1 || *day > days_in_month(*year, *month) {
                    return Some(format!(
                        "{} {year} has no day {day}",
                        MONTHS[*month as usize - 1]
                    ));
                }
                if !(hour.is_finite() && (0.0..=24.0).contains(hour)) {
                    return Some(format!(
                        "the clock time must be between 0 and 24 hours (it is {hour})"
                    ));
                }
                if !(utc_offset.is_finite() && (-12.0..=14.0).contains(utc_offset)) {
                    return Some(format!(
                        "the time zone must be between UTC−12 and UTC+14 (it is {utc_offset} h)"
                    ));
                }
                if !(latitude.is_finite() && (-90.0..=90.0).contains(latitude)) {
                    return Some(format!("the latitude must be between −90° (south) and 90° (north) (it is {latitude})"));
                }
                if !(longitude.is_finite() && (-180.0..=180.0).contains(longitude)) {
                    return Some(format!("the longitude must be between −180° (west) and 180° (east) (it is {longitude})"));
                }
            }
            SunPosition::Direction { towards_sun } => {
                if !finite(towards_sun) || unit(*towards_sun).is_none() {
                    return Some("the direction towards the sun must not be zero".into());
                }
            }
        }
        match self.irradiance {
            Irradiance::ClearSky { tau_b, tau_d, .. } => {
                if !(tau_b.is_finite() && tau_b > 0.0 && tau_b < 3.0) {
                    return Some(format!("the beam optical depth τ_b must be above 0 (the Handbook's tables run from about 0.2 to 1; it is {tau_b})"));
                }
                if !(tau_d.is_finite() && tau_d > 0.0 && tau_d < 6.0) {
                    return Some(format!("the diffuse optical depth τ_d must be above 0 (the Handbook's tables run from about 1.5 to 3.5; it is {tau_d})"));
                }
            }
            Irradiance::Fixed {
                direct_normal,
                diffuse_horizontal,
            } => {
                if !(direct_normal.is_finite() && (0.0..=1500.0).contains(&direct_normal)) {
                    return Some(format!("the direct normal irradiance must be between 0 and the sun's 1367 W/m² outside the air (it is {direct_normal} W/m²)"));
                }
                if !(diffuse_horizontal.is_finite() && (0.0..=1500.0).contains(&diffuse_horizontal))
                {
                    return Some(format!("the diffuse horizontal irradiance must be between 0 and 1500 W/m² (it is {diffuse_horizontal} W/m²)"));
                }
            }
        }
        None
    }

    /// Up in the model's axes for physics `c`: the one given, against gravity, or +Z.
    pub fn up_for(&self, c: &Continuum) -> Resolved<[f64; 3]> {
        if let Some(u) = self.up {
            return Resolved::user(u);
        }
        let at = NodePath::new(&["physics", &c.name]);
        match c.gravity.and_then(|g| unit([-g[0], -g[1], -g[2]])) {
            Some(u) => Resolved::auto(
                u,
                "solar.up",
                "against gravity",
                vec![Input::new(
                    "gravity",
                    format!("{:?} m/s²", c.gravity.unwrap_or_default()),
                )
                .at(at)],
            ),
            None => Resolved::auto(
                [0.0, 0.0, 1.0],
                "solar.up",
                "+Z (the physics has no gravity)",
                vec![],
            ),
        }
    }

    /// The sun and its sunshine `seconds` after the time set (a transient run's time; only
    /// when it follows the run's time), with up `up`.
    pub fn state(&self, up: [f64; 3], seconds: f64) -> Result<SolarState, String> {
        if let Some(p) = self.problem() {
            return Err(p);
        }
        let (towards, elevation, azimuth, day, when) = match &self.sun {
            SunPosition::Calendar {
                year,
                month,
                day,
                hour,
                utc_offset,
                latitude,
                longitude,
                city,
            } => {
                let later = if self.follow_run_time {
                    seconds / 3600.0
                } else {
                    0.0
                };
                let at = sun_at(
                    *year,
                    *month,
                    *day,
                    hour + later,
                    *utc_offset,
                    *latitude,
                    *longitude,
                );
                let s = towards_sun(at.elevation, at.azimuth, up, self.north)
                    .ok_or("north must not point along up: give north a horizontal direction")?;
                let (y, m, d, h) = calendar_date(julian_day(*year, *month, *day, hour + later));
                let place = match city {
                    Some(c) => format!("{c}, "),
                    None => String::new(),
                };
                let ns = if *latitude >= 0.0 { "N" } else { "S" };
                let ew = if *longitude >= 0.0 { "E" } else { "W" };
                let when = format!(
                    "{d} {} {y} at {} ({}), {place}{:.2}° {ns} {:.2}° {ew}",
                    MONTHS[m as usize - 1],
                    clock(h),
                    utc_label(*utc_offset),
                    latitude.abs(),
                    longitude.abs()
                );
                (
                    s,
                    at.elevation,
                    at.azimuth,
                    Some(at.day_of_year),
                    Some(when),
                )
            }
            SunPosition::Direction { towards_sun } => {
                let s =
                    unit(*towards_sun).ok_or("the direction towards the sun must not be zero")?;
                let (h, a) = elevation_azimuth(s, up, self.north)
                    .ok_or("north must not point along up: give north a horizontal direction")?;
                (s, h, a, None, None)
            }
        };
        let (direct_normal, diffuse_horizontal, source) = match self.irradiance {
            Irradiance::ClearSky {
                model,
                tau_b,
                tau_d,
            } => {
                let (b, d) = clear_sky(model, tau_b, tau_d, elevation, day);
                let cloud = if self.sunshine < 1.0 {
                    format!(", sunshine factor {}", self.sunshine)
                } else {
                    String::new()
                };
                (
                    b * self.sunshine,
                    d * self.sunshine,
                    format!(
                        "{} clear sky, τ_b {tau_b}, τ_d {tau_d}{cloud}",
                        model.label()
                    ),
                )
            }
            Irradiance::Fixed {
                direct_normal,
                diffuse_horizontal,
            } => {
                let b = if elevation > 0.0 { direct_normal } else { 0.0 };
                (b, diffuse_horizontal, "given".to_string())
            }
        };
        Ok(SolarState {
            towards,
            elevation,
            azimuth,
            direct_normal,
            diffuse_horizontal,
            when,
            source,
        })
    }

    /// A short description, for the tree.
    pub fn label(&self) -> String {
        match &self.sun {
            SunPosition::Calendar {
                month,
                day,
                hour,
                city,
                latitude,
                longitude,
                ..
            } => {
                let place = city
                    .clone()
                    .unwrap_or_else(|| format!("{latitude:.1}°, {longitude:.1}°"));
                format!(
                    "{place}, {day} {} {}",
                    &MONTHS[(*month as usize).clamp(1, 12) - 1][..3],
                    clock(*hour)
                )
            }
            SunPosition::Direction { .. } => "sun direction given".into(),
        }
    }

    /// Whether the place is the default one (Atlanta), which the user most likely meant to set.
    pub fn default_place(&self) -> bool {
        matches!((&self.sun, &SunPosition::default()),
            (SunPosition::Calendar { latitude, longitude, .. }, SunPosition::Calendar { latitude: l0, longitude: g0, .. })
                if latitude == l0 && longitude == g0)
    }
}

fn physics_mut<'a>(s: &'a mut Setup, name: &str) -> Result<&'a mut Continuum, String> {
    let i = s
        .physics
        .find(name)
        .ok_or_else(|| format!("no physics named \"{name}\""))?;
    Ok(s.physics.get_mut(i).unwrap())
}

/// The tree node of the solar load of physics `physics`.
pub fn node(physics: &str) -> NodePath {
    NodePath::new(&["physics", physics, "solar"])
}

/// `solar.set`: switch the solar load on with `load`, or off (None).
pub fn set(s: &mut Setup, physics: &str, load: Option<SolarLoad>) -> Result<NodePath, String> {
    if let Some(p) = load.as_ref().and_then(|l| l.problem()) {
        return Err(p);
    }
    let c = physics_mut(s, physics)?;
    c.solar = load;
    c.provenance.touch();
    Ok(node(physics))
}

/// `boundary.solar`: what a no-slip wall does with the sunshine (None: black and opaque).
pub fn set_surface(
    s: &mut Setup,
    region: &str,
    name: &str,
    solar: Option<SurfaceSolar>,
) -> Result<NodePath, String> {
    if let Some(p) = solar.as_ref().and_then(|x| x.problem()) {
        return Err(p);
    }
    let i = s
        .regions
        .find(region)
        .ok_or_else(|| format!("no region named \"{region}\""))?;
    let r = s.regions.get_mut(i).unwrap();
    let j = r
        .boundaries
        .find(name)
        .ok_or_else(|| format!("region \"{region}\" has no boundary named \"{name}\""))?;
    let b = r.boundaries.get_mut(j).unwrap();
    if solar.is_some() && !matches!(b.kind, BoundaryKind::Wall { slip: false }) {
        return Err(format!(
            "boundary \"{name}\" is not a no-slip wall: the sun heats walls"
        ));
    }
    b.solar = solar.filter(|x| *x != SurfaceSolar::default());
    b.provenance.touch();
    Ok(NodePath::new(&["regions", region, name]))
}

/// The case check's findings on the solar loads of every physics and the walls' solar
/// properties.
pub fn issues(s: &Setup) -> Vec<Issue> {
    let mut v = Vec::new();
    for c in s.physics.iter() {
        let Some(l) = &c.solar else { continue };
        let n = node(&c.name);
        let off = json!({"physics": c.name, "solar": null});
        if let Some(p) = l.problem() {
            v.push(Issue::error(n.clone(), p).rule("solar.settings"));
            continue;
        }
        let up = l.up_for(c).value;
        if compass(up, l.north).is_none() {
            // +Y, or −Z when up is ±Y (then +X is east, as on a 2D site in the xy plane)
            let (north, label) = if compass(up, DEFAULT_NORTH).is_some() {
                (DEFAULT_NORTH, "Make +Y north")
            } else {
                ([0.0, 0.0, -1.0], "Make −Z north (+X east)")
            };
            let fixed = SolarLoad { north, ..l.clone() };
            v.push(
                Issue::error(n.clone(), format!("north {:?} points along up {:?}: the sun's compass direction needs a horizontal north", l.north, up))
                    .rule("solar.north")
                    .fix(label, "solar.set", json!({"physics": c.name, "solar": fixed})),
            );
        }
        if c.free_surface() {
            v.push(
                Issue::warning(n.clone(), "the two-phase (VOF) solver does not apply solar loads yet: this run leaves the sun out")
                    .rule("solar.free_surface")
                    .fix("Switch the solar load off", "solar.set", off.clone()),
            );
        } else if !c.equation_of_state.is_constant_density() {
            v.push(
                Issue::warning(n.clone(), "the density-based solver does not apply solar loads: this run leaves the sun out")
                    .rule("solar.density_based")
                    .fix("Switch the solar load off", "solar.set", off.clone()),
            );
        }
        if l.default_place() {
            v.push(Issue::info(n.clone(), "the sun stands over the default place, Atlanta (33.63° N, 84.44° W): set your own place, date and time (or pick a city)").rule("solar.default_place"));
        }
        let mut fixed = vec![];
        for r in s.regions.iter().filter(|r| r.physics == c.name) {
            for b in r.boundaries.iter() {
                if matches!(b.kind, BoundaryKind::Wall { slip: false })
                    && matches!(b.thermal, Some(ThermalBc::Temperature { .. }))
                {
                    fixed.push(b.name.clone());
                }
            }
        }
        if !fixed.is_empty() {
            v.push(Issue::info(n.clone(), format!("{} {} a fixed temperature: the sun they absorb shows in Solar heat flux, and the wall takes it, so it does not warm the fluid", fixed.join(", "), if fixed.len() == 1 { "has" } else { "have" })).rule("solar.fixed_temperature"));
        }
    }
    for r in s.regions.iter() {
        for b in r.boundaries.iter() {
            let Some(x) = b.solar else { continue };
            let bn = NodePath::new(&["regions", &r.name, &b.name]);
            if let Some(p) = x.problem() {
                let fixed = SurfaceSolar {
                    absorptivity: (1.0 - x.transmissivity).clamp(0.0, 1.0),
                    transmissivity: x.transmissivity.clamp(0.0, 1.0),
                };
                v.push(
                    Issue::error(bn.clone(), format!("{}: {p}", b.name))
                        .rule("solar.surface")
                        .fix(
                            format!("Absorb {:.2}", fixed.absorptivity),
                            "boundary.solar",
                            json!({"region": r.name, "name": b.name, "solar": fixed}),
                        ),
                );
            }
            if !matches!(b.kind, BoundaryKind::Wall { slip: false }) {
                v.push(
                    Issue::warning(bn, format!("{} is not a no-slip wall: its solar absorptivity and transmissivity are not used", b.name))
                        .rule("solar.surface_kind")
                        .fix("Remove them", "boundary.solar", json!({"region": r.name, "name": b.name, "solar": null})),
                );
            }
        }
    }
    v
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: f64, b: f64, tol: f64, what: &str) {
        assert!(
            (a - b).abs() <= tol,
            "{what}: {a} against {b} (tolerance {tol})"
        );
    }

    /// NREL's Solar Position Algorithm report works an example (Reda & Andreas 2004, rev.
    /// 2008, Table A5.1): 17 October 2003 at 12:30:30 local time, UTC−7, at 39.742476° N,
    /// 105.1786° W (Golden, Colorado), the topocentric zenith angle is 50.11162° and the
    /// azimuth 194.34024° (eastward from north). The Almanac's formulas leave out the
    /// observer's parallax (0.002°) and take the refraction of the standard atmosphere, so
    /// they come within 0.02°.
    #[test]
    fn sun_position_matches_the_nrel_spa_example() {
        let s = sun_at(
            2003,
            10,
            17,
            12.0 + 30.0 / 60.0 + 30.0 / 3600.0,
            -7.0,
            39.742476,
            -105.1786,
        );
        close(90.0 - s.elevation, 50.11162, 0.02, "zenith angle");
        close(s.azimuth, 194.34024, 0.02, "azimuth");
        // the declination of the example, geocentric −9.31434°
        close(s.declination, -9.31434, 0.01, "declination");
        assert_eq!(s.day_of_year, 290);
    }

    /// Meeus (1998), Example 25.a: on 1992 October 13.0 the Sun's apparent right ascension is
    /// 13h 13m 31.4s (198.38083°) and its declination −7° 47′ 06″ (−7.78507°).
    #[test]
    fn sun_coordinates_match_meeus_example_25a() {
        let jd = julian_day(1992, 10, 13, 0.0);
        assert_eq!(jd, 2_448_908.5);
        let (ra, dec, _) = solar_coordinates(jd);
        close(ra, 198.38083, 0.01, "right ascension");
        close(dec, -7.78507, 0.01, "declination");
        let (y, m, d, h) = calendar_date(jd + 0.75);
        assert_eq!((y, m, d), (1992, 10, 13));
        close(h, 18.0, 1e-6, "hours");
    }

    /// The ASHRAE 2021 climatic design table of Atlanta (WMO 722190, 33.630° N, 84.442° W,
    /// UTC−5) gives for July τ_b = 0.515 and τ_d = 2.065 and, at solar noon on the 21st, a
    /// beam normal irradiance of 248 Btu/(h·ft²) and a diffuse horizontal one of 53
    /// Btu/(h·ft²); the 2013 model reproduces them within the table's rounding.
    #[test]
    fn clear_sky_matches_the_ashrae_table_for_atlanta_in_july() {
        let (noon, _) = sun_times(2021, 7, 21, -5.0, 33.630, -84.442);
        let s = sun_at(2021, 7, 21, noon, -5.0, 33.630, -84.442);
        close(s.azimuth, 180.0, 0.5, "the sun is south at solar noon");
        let (b, d) = clear_sky(
            ClearSkyModel::Ashrae2013,
            TAU_B,
            TAU_D,
            s.elevation,
            Some(s.day_of_year),
        );
        close(b / W_PER_BTU_H_FT2, 248.0, 1.0, "beam normal, Btu/(h·ft²)");
        close(
            d / W_PER_BTU_H_FT2,
            53.0,
            1.0,
            "diffuse horizontal, Btu/(h·ft²)",
        );
        // no sun below the horizon
        assert_eq!(
            clear_sky(ClearSkyModel::Ashrae2009, TAU_B, TAU_D, -2.0, None),
            (0.0, 0.0)
        );
        // the air mass is 1 overhead and about 38 at the horizon (Kasten & Young 1989: 37.92)
        close(air_mass(90.0), 1.0, 1e-3, "air mass overhead");
        close(air_mass(0.0), 37.92, 0.1, "air mass at the horizon");
    }

    #[test]
    fn day_length_at_the_equator_at_the_equinox() {
        let (noon, times) = sun_times(2026, 3, 20, 0.0, 0.0, 0.0);
        let (rise, set) = times.unwrap();
        // the equation of time is about −7.5 min then; refraction and the sun's radius add
        // about 6.5 min of day to 12 h
        close(noon, 12.0 + 7.5 / 60.0, 0.05, "solar noon");
        close(set - rise, 12.0 + 6.5 / 60.0, 0.05, "day length");
        // the polar night has no sunrise
        assert!(sun_times(2026, 12, 21, 1.0, 78.2, 15.6).1.is_none());
    }

    #[test]
    fn directions_in_the_model() {
        let up = [0.0, 0.0, 1.0];
        let e = towards_sun(0.0, 90.0, up, DEFAULT_NORTH).unwrap();
        close(e[0], 1.0, 1e-12, "east is +X when +Y is north and +Z up");
        let s = towards_sun(30.0, 180.0, up, DEFAULT_NORTH).unwrap();
        close(s[1], -30f64.to_radians().cos(), 1e-12, "south");
        close(s[2], 0.5, 1e-12, "up");
        let (h, a) = elevation_azimuth(s, up, DEFAULT_NORTH).unwrap();
        close(h, 30.0, 1e-9, "elevation back");
        close(a, 180.0, 1e-9, "azimuth back");
        // a 2D model in the xy plane with gravity along −y: up is +Y, so north must be another way
        assert!(compass([0.0, 1.0, 0.0], DEFAULT_NORTH).is_none());
        let w = towards_sun(0.0, 270.0, [0.0, 1.0, 0.0], [0.0, 0.0, -1.0]).unwrap();
        close(w[0], -1.0, 1e-12, "west is −X with north −Z and up +Y");
    }

    fn setup() -> Setup {
        serde_json::from_value(json!({
            "physics": [{"name": "Air", "phases": {"type": "single", "material": "Air"}, "time": "steady", "turbulence": "k_omega_sst",
                         "gravity": [0.0, 0.0, -9.81], "initial": {"type": "uniform", "velocity": [0.0, 0.0, 0.0]}}],
            "regions": [{"name": "Room", "physics": "Air", "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                         "boundaries": [
                            {"name": "Floor", "surfaces": ["domain/z-"], "type": "wall"},
                            {"name": "Window", "surfaces": ["domain/y-"], "type": "wall"},
                            {"name": "Ceiling", "surfaces": ["domain/z+"], "type": "wall", "thermal": {"type": "temperature", "value": 293.15}},
                            {"name": "Supply", "surfaces": ["domain/x-"], "type": "inlet", "speed": 1.0, "direction": [1.0, 0.0, 0.0]}]}]
        }))
        .unwrap()
    }

    fn rules(s: &Setup) -> Vec<String> {
        issues(s).into_iter().map(|i| i.rule).collect()
    }

    #[test]
    fn the_check_and_the_commands() {
        let mut s = setup();
        assert!(s.physics.get(0).unwrap().solar.is_none());
        s.apply(crate::setup::SetupEdit::SetSolar {
            physics: "Air".into(),
            solar: Some(SolarLoad::default()),
        })
        .unwrap();
        let r = rules(&s);
        assert!(r.contains(&"solar.default_place".to_string()), "{r:?}");
        assert!(r.contains(&"solar.fixed_temperature".to_string()), "{r:?}");
        // up comes from gravity, with where it came from
        let c = s.physics.get(0).unwrap().clone();
        let up = c.solar.as_ref().unwrap().up_for(&c);
        assert!(up.is_auto() && up.value == [0.0, 0.0, 1.0], "{up:?}");
        // north along up has no compass
        let along = SolarLoad {
            north: [0.0, 0.0, 2.0],
            ..SolarLoad::default()
        };
        set(&mut s, "Air", Some(along)).unwrap();
        assert!(rules(&s).contains(&"solar.north".to_string()));
        // its fix is a whole solar.set that keeps the rest and makes +Y north
        let f = issues(&s)
            .into_iter()
            .find(|i| i.rule == "solar.north")
            .and_then(|i| i.fix)
            .unwrap();
        assert_eq!(f.command, "solar.set");
        let fixed: SolarLoad = serde_json::from_value(f.params["solar"].clone()).unwrap();
        assert_eq!(fixed.north, DEFAULT_NORTH);
        assert_eq!(fixed.sun, SolarLoad::default().sun);
        set(&mut s, "Air", Some(fixed)).unwrap();
        assert!(!rules(&s).contains(&"solar.north".to_string()));
        // with up along Y, north is −Z
        let y_up = SolarLoad {
            north: [0.0, 1.0, 0.0],
            up: Some([0.0, 1.0, 0.0]),
            ..SolarLoad::default()
        };
        set(&mut s, "Air", Some(y_up)).unwrap();
        let f = issues(&s)
            .into_iter()
            .find(|i| i.rule == "solar.north")
            .and_then(|i| i.fix)
            .unwrap();
        assert_eq!(f.params["solar"]["north"], json!([0.0, 0.0, -1.0]));
        // a window: glazing lets sunshine through
        s.apply(crate::setup::SetupEdit::SetBoundarySolar {
            region: "Room".into(),
            name: "Window".into(),
            solar: Some(SurfaceSolar {
                absorptivity: 0.1,
                transmissivity: 0.8,
            }),
        })
        .unwrap();
        let w = s
            .regions
            .get(0)
            .unwrap()
            .boundaries
            .by_name("Window")
            .unwrap()
            .solar;
        assert_eq!(
            w,
            Some(SurfaceSolar {
                absorptivity: 0.1,
                transmissivity: 0.8
            })
        );
        // too much, and not on an inlet
        assert!(set_surface(
            &mut s,
            "Room",
            "Window",
            Some(SurfaceSolar {
                absorptivity: 0.5,
                transmissivity: 0.8
            })
        )
        .is_err());
        assert!(
            set_surface(&mut s, "Room", "Supply", Some(SurfaceSolar::default()))
                .unwrap_err()
                .contains("not a no-slip wall")
        );
        // black and opaque is the default, and not stored
        set_surface(&mut s, "Room", "Floor", Some(SurfaceSolar::default())).unwrap();
        assert!(s
            .regions
            .get(0)
            .unwrap()
            .boundaries
            .by_name("Floor")
            .unwrap()
            .solar
            .is_none());
        // a file edited by hand: the check finds it and offers the fix
        let i = s.regions.find("Room").unwrap();
        let j = s.regions.get(0).unwrap().boundaries.find("Window").unwrap();
        s.regions
            .get_mut(i)
            .unwrap()
            .boundaries
            .get_mut(j)
            .unwrap()
            .solar = Some(SurfaceSolar {
            absorptivity: 0.5,
            transmissivity: 0.8,
        });
        let found = issues(&s);
        let bad = found.iter().find(|x| x.rule == "solar.surface").unwrap();
        assert!(bad.fix.is_some());
        // round trip through JSON
        let text = serde_json::to_string(&s).unwrap();
        let back: Setup = serde_json::from_str(&text).unwrap();
        assert_eq!(
            back.physics.get(0).unwrap().solar,
            s.physics.get(0).unwrap().solar
        );
        set(&mut s, "Air", None).unwrap();
        assert!(s.physics.get(0).unwrap().solar.is_none());
        assert!(set(&mut s, "Nothing", None).is_err());
    }

    #[test]
    fn settings_load_set_and_check() {
        let l: SolarLoad = serde_json::from_value(json!({})).unwrap();
        assert_eq!(l, SolarLoad::default());
        let l: SolarLoad = serde_json::from_value(json!({
            "sun": {"type": "calendar", "year": 2026, "month": 6, "day": 21, "hour": 13.5, "utc_offset": 2, "latitude": 59.913, "longitude": 10.739},
            "irradiance": {"type": "fixed", "direct_normal": 800, "diffuse_horizontal": 100},
            "sunshine": 0.8
        }))
        .unwrap();
        assert!(l.problem().is_none());
        assert!(!l.default_place());
        let st = l.state([0.0, 0.0, 1.0], 0.0).unwrap();
        // Oslo at midsummer: the sun about 53° up at 13:30 summer time
        assert!(
            st.elevation > 50.0 && st.elevation < 54.5,
            "{}",
            st.elevation
        );
        // given values are taken as they are, the sunshine factor is for the clear sky
        assert_eq!((st.direct_normal, st.diffuse_horizontal), (800.0, 100.0));
        assert!(st
            .when
            .unwrap()
            .starts_with("21 June 2026 at 13:30 (UTC+2)"));
        let bad = SolarLoad {
            sun: SunPosition::Calendar {
                year: 2026,
                month: 2,
                day: 30,
                hour: 12.0,
                utc_offset: 0.0,
                latitude: 0.0,
                longitude: 0.0,
                city: None,
            },
            ..SolarLoad::default()
        };
        assert!(bad.problem().unwrap().contains("no day 30"));
        assert!(SurfaceSolar {
            absorptivity: 0.5,
            transmissivity: 0.8
        }
        .problem()
        .is_some());
        assert!(SurfaceSolar {
            absorptivity: 0.1,
            transmissivity: 0.8
        }
        .problem()
        .is_none());
        assert_eq!(find_city("new york").map(|c| c.utc_offset), Some(-5.0));
        assert_eq!(find_city("São Paulo").map(|c| c.name), Some("Sao Paulo"));
        assert_eq!(clock(13.5), "13:30");
        assert_eq!(utc_label(5.5), "UTC+5:30");
        assert_eq!(utc_label(-5.0), "UTC−5");
    }
}
