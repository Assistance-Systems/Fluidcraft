// SPDX-License-Identifier: AGPL-3.0-or-later
//! Far-field noise for FluidCraft: aero- and hydroacoustics by acoustic analogies.
//!
//! A transient run records the flow on the case's source surfaces (`acoustics` in the case, see
//! [`fluidcraft_case::acoustics`]); from that record this crate computes the sound pressure at
//! the receivers and its spectra.
//!
//! * [`fwh`] – the Ffowcs Williams–Hawkings equation in Farassat's formulation 1A, on solid
//!   walls and on permeable surfaces, evaluated in advanced time (source-time dominant), and
//!   Curle's compact dipole.
//! * [`geometry`] – permeable source surfaces (sphere, cylinder, box) cut into panels.
//! * [`record`] – the surface record a run writes in its folder, in chunks.
//! * [`recorder`] – what samples a run's flow onto the source surfaces as it goes.
//! * [`farfield`] – from a run's record to the receivers' pressure, spectra and levels.
//! * [`signal`] – Welch spectra, narrow-band levels, OASPL, third-octave bands, A-weighting.
//! * [`analytic`] – exact fields of point sources (code verification and reference values).
//!
//! Sources: Ffowcs Williams & Hawkings 1969 (Phil. Trans. R. Soc. A 264, 321–342); Farassat
//! 2007 (NASA/TM-2007-214853); Brentner & Farassat 2003 (Prog. Aerosp. Sci. 39, 83–120);
//! Di Francescantonio 1997 (J. Sound Vib. 202, 491–509); Casalino 2003 (J. Sound Vib. 261,
//! 583–612); Curle 1955 (Proc. R. Soc. Lond. A 231, 505–514); Welch 1967 (IEEE Trans. Audio
//! Electroacoust. 15, 70–73); IEC 61260-1:2014; IEC 61672-1:2013; ISO 1683:2015.

pub mod analytic;
pub mod farfield;
pub mod fwh;
pub mod geometry;
pub mod record;
pub mod recorder;
pub mod signal;
