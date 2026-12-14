// SPDX-License-Identifier: AGPL-3.0-or-later
//! Named objects in ordered lists, the way the simulation tree keeps them. Names are unique
//! within a list; other objects refer to them by name.

use serde::{Deserialize, Serialize};

/// An object with a user-visible name.
pub trait Named {
    fn name(&self) -> &str;
    fn set_name(&mut self, name: String);
}

/// An ordered list of objects with unique names.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(transparent)]
#[cfg_attr(feature = "schema", derive(schemars::JsonSchema))]
pub struct ObjectList<T>(pub Vec<T>);

impl<T> Default for ObjectList<T> {
    fn default() -> Self {
        ObjectList(Vec::new())
    }
}

impl<T: Named + Clone> ObjectList<T> {
    pub fn len(&self) -> usize {
        self.0.len()
    }

    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    pub fn get(&self, i: usize) -> Option<&T> {
        self.0.get(i)
    }

    pub fn get_mut(&mut self, i: usize) -> Option<&mut T> {
        self.0.get_mut(i)
    }

    pub fn iter(&self) -> std::slice::Iter<'_, T> {
        self.0.iter()
    }

    pub fn find(&self, name: &str) -> Option<usize> {
        self.0.iter().position(|o| o.name() == name)
    }

    pub fn by_name(&self, name: &str) -> Option<&T> {
        self.0.iter().find(|o| o.name() == name)
    }

    /// `base`, or `base 2`, `base 3`, … if that is taken.
    pub fn unique_name(&self, base: &str) -> String {
        let base = base.trim();
        let base = if base.is_empty() { "Object" } else { base };
        if self.find(base).is_none() {
            return base.to_string();
        }
        (2..).map(|k| format!("{base} {k}")).find(|n| self.find(n).is_none()).unwrap()
    }

    /// Append `item`, renaming it if its name is taken. Returns its index.
    pub fn add(&mut self, mut item: T) -> usize {
        let n = self.unique_name(item.name());
        item.set_name(n);
        self.0.push(item);
        self.0.len() - 1
    }

    /// Insert a copy of item `i` right after it, named "<name> copy".
    pub fn duplicate(&mut self, i: usize) -> Option<usize> {
        let mut c = self.0.get(i)?.clone();
        c.set_name(self.unique_name(&format!("{} copy", c.name())));
        self.0.insert(i + 1, c);
        Some(i + 1)
    }

    pub fn remove(&mut self, i: usize) -> Option<T> {
        (i < self.0.len()).then(|| self.0.remove(i))
    }

    /// Move item `i` by `by` places: one up (`-1`), one down (`+1`), or further (a drag in the
    /// tree), the items in between closing up. Returns its new index.
    pub fn shift(&mut self, i: usize, by: isize) -> Option<usize> {
        let j = i.checked_add_signed(by)?;
        if i >= self.0.len() || j >= self.0.len() {
            return None;
        }
        let item = self.0.remove(i);
        self.0.insert(j, item);
        Some(j)
    }

    /// Check a new name for item `i`: not empty and not used by another item.
    pub fn check_name(&self, i: usize, name: &str) -> Result<String, String> {
        let name = name.trim();
        if name.is_empty() {
            return Err("a name cannot be empty".into());
        }
        match self.find(name) {
            Some(j) if j != i => Err(format!("\"{name}\" is already used")),
            _ => Ok(name.to_string()),
        }
    }
}

impl<T> FromIterator<T> for ObjectList<T> {
    fn from_iter<I: IntoIterator<Item = T>>(it: I) -> Self {
        ObjectList(it.into_iter().collect())
    }
}

/// Implement [`Named`] for structs with a `name: String` field.
macro_rules! named {
    ($($t:ty),*) => {$(
        impl $crate::objects::Named for $t {
            fn name(&self) -> &str {
                &self.name
            }
            fn set_name(&mut self, name: String) {
                self.name = name;
            }
        }
    )*};
}
pub(crate) use named;
