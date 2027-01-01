//! The Output window's view of Studio's log: filter chips (All / Problems / Agent / Macro), Clear,
//! Copy all, a time stamp per line, and a line that names a node selects it. View state only: the
//! log itself (`Studio::log`) is never changed, so Show log of a run still finds its lines.

use crate::tree::NodeId;
use std::collections::HashMap;
use std::time::Instant;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum Filter {
    #[default]
    All,
    Problems,
    Agent,
    Macro,
}

impl Filter {
    pub const ALL: [Filter; 4] = [Filter::All, Filter::Problems, Filter::Agent, Filter::Macro];

    pub fn label(self) -> &'static str {
        match self {
            Filter::All => "All",
            Filter::Problems => "Problems",
            Filter::Agent => "Agent",
            Filter::Macro => "Macro",
        }
    }

    pub fn tip(self) -> &'static str {
        match self {
            Filter::All => "Every line",
            Filter::Problems => "Only errors",
            Filter::Agent => "Commands an agent (MCP client) ran",
            Filter::Macro => "Lines from recording and playing macros",
        }
    }

    /// Whether a line (an error or not, with its text) is shown under this filter.
    pub fn shows(self, err: bool, text: &str) -> bool {
        match self {
            Filter::All => true,
            Filter::Problems => err,
            Filter::Agent => text.starts_with("agent:"),
            Filter::Macro => text.to_lowercase().starts_with("macro"),
        }
    }
}

/// Per-line extras kept beside the log: when the line came and the node it is about.
#[derive(Clone, Debug)]
pub struct Meta {
    pub at_s: f32,
    pub node: Option<NodeId>,
}

pub struct OutLog {
    pub filter: Filter,
    meta: Vec<Meta>,
    /// Lines before this index were cleared from the window.
    cleared: usize,
    /// What stood over them of the latest run, by its number, when they were cleared.
    cleared_head: Option<(u64, String)>,
    nodes: HashMap<usize, NodeId>,
    start: Instant,
}

impl Default for OutLog {
    fn default() -> Self {
        OutLog { filter: Filter::All, meta: vec![], cleared: 0, cleared_head: None, nodes: HashMap::new(), start: Instant::now() }
    }
}

/// "mm:ss" (or "h:mm:ss") since Studio started.
pub fn stamp(s: f32) -> String {
    let s = s.max(0.0) as u64;
    if s >= 3600 {
        format!("{}:{:02}:{:02}", s / 3600, s / 60 % 60, s % 60)
    } else {
        format!("{:02}:{:02}", s / 60, s % 60)
    }
}

impl OutLog {
    /// Remember that the line at `index` is about `node` (clicking it selects the node).
    pub fn set_node(&mut self, index: usize, node: NodeId) {
        self.nodes.insert(index, node);
    }

    /// Give lines added since the last call their time stamp.
    pub fn sync(&mut self, log: &[(bool, String)]) {
        let now = self.start.elapsed().as_secs_f32();
        while self.meta.len() < log.len() {
            let i = self.meta.len();
            self.meta.push(Meta { at_s: now, node: self.nodes.remove(&i) });
        }
        self.meta.truncate(log.len());
        self.cleared = self.cleared.min(log.len());
    }

    /// Empty the window: of the lines, and of what stands over them of the latest run, `head`.
    pub fn clear(&mut self, log: &[(bool, String)], head: Option<(u64, &str)>) {
        self.cleared = log.len();
        self.cleared_head = head.map(|(run, text)| (run, text.to_string()));
    }

    /// Whether `head`, of the latest run, stands over the lines: until it is cleared or a filter is picked.
    pub fn shows_head(&self, head: (u64, &str)) -> bool {
        self.filter == Filter::All && self.cleared_head.as_ref().is_none_or(|(run, text)| (*run, text.as_str()) != head)
    }

    /// The lines to show: index in the log, the line, its extras.
    pub fn visible<'a>(&'a self, log: &'a [(bool, String)]) -> impl Iterator<Item = (usize, &'a (bool, String), Option<&'a Meta>)> + 'a {
        let f = self.filter;
        log.iter().enumerate().skip(self.cleared).filter(move |(_, (e, t))| f.shows(*e, t)).map(|(i, l)| (i, l, self.meta.get(i)))
    }

    /// One line as text: "[mm:ss] message".
    pub fn line_text(&self, i: usize, log: &[(bool, String)]) -> String {
        let t = self.meta.get(i).map(|m| format!("[{}] ", stamp(m.at_s))).unwrap_or_default();
        format!("{t}{}", log[i].1)
    }

    /// Everything shown, one line each, for Copy all.
    pub fn copy_all(&self, log: &[(bool, String)]) -> String {
        self.visible(log).map(|(i, _, _)| self.line_text(i, log)).collect::<Vec<_>>().join("\n")
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn log() -> Vec<(bool, String)> {
        vec![(false, "opened wing".into()), (false, "agent: scene.add".into()), (true, "agent: value.set failed: no such field".into()), (true, "preflight: no inlet".into()), (false, "Macro: played Warm-up".into())]
    }

    #[test]
    fn filters_pick_their_lines() {
        let l = log();
        let mut o = OutLog::default();
        o.sync(&l);
        let n = |f: Filter, o: &mut OutLog| {
            o.filter = f;
            o.visible(&l).map(|(i, _, _)| i).collect::<Vec<_>>()
        };
        assert_eq!(n(Filter::All, &mut o), [0, 1, 2, 3, 4]);
        assert_eq!(n(Filter::Problems, &mut o), [2, 3]);
        assert_eq!(n(Filter::Agent, &mut o), [1, 2]);
        assert_eq!(n(Filter::Macro, &mut o), [4]);
    }

    #[test]
    fn clear_hides_old_lines_but_keeps_the_log() {
        let mut l = log();
        let mut o = OutLog::default();
        o.sync(&l);
        let head = (3, "8300 cells");
        assert!(o.shows_head(head));
        o.clear(&l, Some(head));
        assert_eq!((o.visible(&l).count(), o.shows_head(head)), (0, false));
        l.push((false, "new".into()));
        o.sync(&l);
        assert_eq!((o.visible(&l).count(), o.shows_head(head)), (1, false));
        assert_eq!(l.len(), 6);
        // the next run has its own, also when that says the same
        assert!(o.shows_head((4, "8300 cells")) && o.shows_head((3, "could not start")));
        o.filter = Filter::Problems;
        assert!(!o.shows_head((4, "8300 cells")));
    }

    #[test]
    fn copy_all_has_stamps_and_follows_the_filter() {
        let l = log();
        let mut o = OutLog::default();
        o.sync(&l);
        o.filter = Filter::Problems;
        let t = o.copy_all(&l);
        assert_eq!(t.lines().count(), 2);
        assert!(t.starts_with("[00:00] agent: value.set failed"), "{t}");
    }

    #[test]
    fn a_line_keeps_its_node() {
        let l = log();
        let mut o = OutLog::default();
        o.set_node(1, NodeId::Solver);
        o.sync(&l);
        assert_eq!(o.visible(&l).find(|(i, _, _)| *i == 1).and_then(|(_, _, m)| m.and_then(|m| m.node.clone())), Some(NodeId::Solver));
    }

    #[test]
    fn stamps() {
        assert_eq!(stamp(75.4), "01:15");
        assert_eq!(stamp(3725.0), "1:02:05");
    }
}
