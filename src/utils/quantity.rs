//! Amount of sequence to generate.

use std::str::FromStr;

/// Amount of sequence to generate: a mean depth over the reference, or a number of bases.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Quantity {
    Coverage(f64),
    Bases(u64),
}

impl Quantity {
    /// Target number of bases, given the total reference length.
    pub fn bases(self, reference_len: u64) -> u64 {
        match self {
            Quantity::Coverage(x) => (x * reference_len as f64).round() as u64,
            Quantity::Bases(n) => n,
        }
    }
}

impl FromStr for Quantity {
    type Err = String;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        let s = s.trim();
        let (number, multiplier) = match s.chars().last().map(|c| c.to_ascii_uppercase()) {
            Some('X') => {
                let x: f64 = s[..s.len() - 1]
                    .parse()
                    .map_err(|_| format!("invalid coverage: {s}"))?;
                if !(x.is_finite() && x > 0.0) {
                    return Err(format!("coverage must be positive: {s}"));
                }
                return Ok(Quantity::Coverage(x));
            }
            Some('K') => (&s[..s.len() - 1], 1e3),
            Some('M') => (&s[..s.len() - 1], 1e6),
            Some('G') => (&s[..s.len() - 1], 1e9),
            _ => (s, 1.0),
        };
        let n: f64 = number
            .parse()
            .map_err(|_| format!("invalid quantity: {s} (e.g. 50x, 1.5G, 500M, 250000)"))?;
        let bases = (n * multiplier).round();
        if !(bases.is_finite() && bases >= 1.0) {
            return Err(format!("quantity must be positive: {s}"));
        }
        Ok(Quantity::Bases(bases as u64))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_parse_quantity() {
        assert_eq!("50x".parse(), Ok(Quantity::Coverage(50.0)));
        assert_eq!("0.5X".parse(), Ok(Quantity::Coverage(0.5)));
        assert_eq!("1.5G".parse(), Ok(Quantity::Bases(1_500_000_000)));
        assert_eq!("500m".parse(), Ok(Quantity::Bases(500_000_000)));
        assert_eq!("250K".parse(), Ok(Quantity::Bases(250_000)));
        assert_eq!("250000".parse(), Ok(Quantity::Bases(250_000)));
        for bad in ["", "x", "abc", "0x", "-5x", "0", "-1M", "1.5Q", "infx"] {
            assert!(bad.parse::<Quantity>().is_err(), "{bad} should be rejected");
        }
    }

    #[test]
    fn test_quantity_bases() {
        assert_eq!(Quantity::Coverage(2.5).bases(1000), 2500);
        assert_eq!(Quantity::Bases(42).bases(1000), 42);
    }
}
