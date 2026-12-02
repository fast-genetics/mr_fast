//! The changes of the default mode, one name and one switch each.
//!
//! The exact mode is `Fixes::none()`: the originals, errors included. The default mode is
//! `Fixes::all()`. Each change can be switched off alone (`--without NAME` on the command
//! line), so that its effect is counted against the exact mode on the whole answer key
//! (step 7 of the port-tool skill). What each change is, and the line of the original it
//! corrects, is in `docs/notes/`.

/// One change. The order is the order of `ALL` and of the notes.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct Fix {
    bit: u32,
    /// The name on the command line and in the notes.
    pub name: &'static str,
    /// The command it belongs to.
    pub part: &'static str,
    /// One line for `--help` and the log.
    pub what: &'static str,
}

macro_rules! fixes {
    ($( $id:ident = $name:literal, $part:literal, $what:literal; )*) => {
        fixes!(@n 0u32; $( $id = $name, $part, $what; )*);
        /// Every change, in order.
        pub const ALL: &[Fix] = &[$( $id ),*];
    };
    (@n $n:expr; $id:ident = $name:literal, $part:literal, $what:literal; $( $rest:tt )*) => {
        pub const $id: Fix = Fix { bit: $n, name: $name, part: $part, what: $what };
        fixes!(@n $n + 1u32; $( $rest )*);
    };
    (@n $n:expr;) => {};
}

fixes! {
    // How the work is laid out (no error of the originals; what makes many pairs practical).
    SEED_PER_PAIR = "seed-per-pair", "mr, presso",
        "each pair has its own random stream, from --seed and the pair's ids";
    PAIR_ISOLATION = "pair-isolation", "all",
        "a pair, id or exposure on which the original stops does not stop the others";
    // TwoSampleMR: mr(), sensitivity, Steiger.
    STEIGER_OUTCOME_R = "steiger-outcome-r", "mr",
        "mr_steiger sums the outcome's r from the outcome's values";
    STEIGER_P_ZERO = "steiger-p-zero", "mr",
        "a variant without an r for the outcome is left out, as one without an r for the exposure is, and stops nothing";
    STEIGER_ALIGNMENT = "steiger-alignment", "mr",
        "values computed for some variants stay with those variants";
    STEIGER_R_FROM_BETA = "steiger-r-from-beta", "mr",
        "a variant's r comes from its effect, standard error and sample size, as in steiger_filtering, and from its p-value only where those are missing";
    STEIGER_KEPT_VARIANTS = "steiger-kept-variants", "mr",
        "the Steiger test runs on the variants the MR estimate uses (mr_keep), not on every row of the pair";
    // TwoSampleMR: harmonise_data().
    HARMONISE_COLUMN_NAMES = "harmonise-column-names", "harmonise",
        "an input column named remove, palindromic or ambiguous does not keep every variant";
    HARMONISE_TEXT_ALLELES = "harmonise-text-alleles", "harmonise",
        "alleles T and F are alleles, not the logical values";
    // TwoSampleMR: multivariable functions.
    MV_ALIASED = "mv-aliased", "mv",
        "an exposure the regression cannot estimate is NA, and the others keep their own estimate";
    MV_RESIDUAL_ALIGNMENT = "mv-residual-alignment", "mv",
        "residuals stay with their variants when a row has a missing value";
    MV_PLOT_MISSING_EFFECT = "mv-plot-missing-effect", "mv",
        "a missing effect on an exposure does not stop the function where it prepares a plot";
    // MR-PRESSO.
    PRESSO_SAMPLE_ONE = "presso-sample-one", "presso",
        "with one variant left that is not an outlier, that variant is drawn";
    PRESSO_CORRECTED_ESTIMATE = "presso-corrected-estimate", "presso",
        "the outlier-corrected estimate is given when outliers were found, with or without the distortion test";
    // ieugwasr.
    CLUMP_NAMES = "clump-names", "clump",
        "index variants whose names read as numbers or logical values are kept";
    CLUMP_SINGLE_VARIANT = "clump-single-variant", "clump",
        "an id with a single row is clumped as any other: its variant is kept only if it is in the panel and PLINK keeps it";
    CLUMP_TINY_P = "clump-tiny-p", "clump",
        "p-values written below the smallest double are ordered as written, and those written as 0 by effect over standard error, where the original ties them";
}

/// A set of changes.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct Fixes(u64);

impl Fixes {
    /// The exact mode: the originals as they are.
    pub const fn none() -> Fixes {
        Fixes(0)
    }
    /// The default mode: every change.
    pub fn all() -> Fixes {
        Fixes(ALL.iter().fold(0, |s, f| s | 1u64 << f.bit))
    }
    pub fn has(self, fix: Fix) -> bool {
        self.0 >> fix.bit & 1 == 1
    }
    pub fn with(self, fix: Fix) -> Fixes {
        Fixes(self.0 | 1u64 << fix.bit)
    }
    pub fn without(self, fix: Fix) -> Fixes {
        Fixes(self.0 & !(1u64 << fix.bit))
    }
    pub fn is_none(self) -> bool {
        self.0 == 0
    }
    /// The changes of the set, in order.
    pub fn list(self) -> Vec<Fix> {
        ALL.iter().copied().filter(|f| self.has(*f)).collect()
    }
    /// `names` is a comma-separated list of names; an unknown name is an error.
    pub fn without_names(self, names: &str) -> Result<Fixes, String> {
        let mut set = self;
        for name in names.split(',').map(str::trim).filter(|n| !n.is_empty()) {
            match by_name(name) {
                Some(fix) => set = set.without(fix),
                None => return Err(format!("no change is named `{name}` (the names: {})", names_text())),
            }
        }
        Ok(set)
    }
}

pub fn by_name(name: &str) -> Option<Fix> {
    ALL.iter().copied().find(|f| f.name == name)
}

fn names_text() -> String {
    ALL.iter().map(|f| f.name).collect::<Vec<_>>().join(", ")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sets() {
        assert!(Fixes::none().is_none());
        assert_eq!(Fixes::all().list().len(), ALL.len());
        for (i, f) in ALL.iter().enumerate() {
            assert_eq!(f.bit as usize, i);
            assert!(Fixes::all().has(*f));
            assert!(!Fixes::all().without(*f).has(*f));
            assert_eq!(Fixes::none().with(*f).list(), vec![*f]);
            assert_eq!(by_name(f.name), Some(*f));
            assert_eq!(ALL.iter().filter(|g| g.name == f.name).count(), 1);
        }
        let set = Fixes::all().without_names("mv-aliased, clump-names").unwrap();
        assert!(!set.has(MV_ALIASED) && !set.has(CLUMP_NAMES) && set.has(SEED_PER_PAIR));
        assert!(Fixes::all().without_names("nothing").is_err());
    }
}
