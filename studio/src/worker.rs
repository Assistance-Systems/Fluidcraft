//! The run engine is the shared one in `fluidcraft_api::run`, the same that the MCP server and
//! scripts use; the session (`fluidcraft_api::Session`) starts runs and sends their events to
//! the window.

pub use fluidcraft_api::run::RunEvent as FromWorker;
