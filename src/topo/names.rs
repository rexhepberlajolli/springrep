use std::{collections::BTreeSet, fmt};

/// The name a feature gave a face: `feature.face`. A face can
/// carry several (see doc/design.md, "History").
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct FaceName {
    pub feature: String,
    pub face: String,
}

impl FaceName {
    /// The face a sweep or loft starts from: its profile on the sketch plane, or its first section.
    pub const START: &'static str = "start";
    /// The face a sweep or loft ends on.
    pub const END: &'static str = "end";
    /// A circle's one edge, and every side face of a loft.
    pub const SIDE: &'static str = "side";
    /// `feature`'s face for each of `names`.
    pub(crate) fn all<'a>(
        feature: &str,
        names: impl IntoIterator<Item = &'a String>,
    ) -> Vec<FaceName> {
        let names = names.into_iter();
        names.map(|n| FaceName::new(feature, n.clone())).collect()
    }

    /// The faces of the cavity a shell makes.
    pub const INNER: &'static str = "inner";

    /// The parts of a face that was split along a line, to the left and to the right of it. The part
    /// keeps the names of the face beside this one.
    pub const LEFT_PART: &'static str = "left_part";
    pub const RIGHT_PART: &'static str = "right_part";

    pub fn new(feature: impl Into<String>, face: impl Into<String>) -> FaceName {
        FaceName {
            feature: feature.into(),
            face: face.into(),
        }
    }

    /// Whether it says which part of a split face one is.
    pub fn is_part(&self) -> bool {
        self.face == Self::LEFT_PART || self.face == Self::RIGHT_PART
    }

    /// Whether faces with these names are of the two sides of one split.
    pub(crate) fn are_split(one: &BTreeSet<FaceName>, other: &BTreeSet<FaceName>) -> bool {
        one.iter().filter(|name| name.is_part()).any(|name| {
            let mut others = other.iter().filter(|other| other.is_part());
            others.any(|other| other.feature == name.feature && other.face != name.face)
        })
    }
}

impl fmt::Display for FaceName {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}.{}", self.feature, self.face)
    }
}
