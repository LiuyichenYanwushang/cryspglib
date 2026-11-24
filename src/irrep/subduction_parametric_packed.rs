//! Private R64 bulk-audit data. Decoding a PIR does not register it for subduction.
//! The v1 layout and provenance are documented in scripts/pack_parametric_irreps.py.

static DATA: &[u8] = include_bytes!("subduction_parametric_packed.bin");
const MAGIC: &[u8; 8] = b"PIRPACK1";
const RECORD_COUNT: usize = 5376;
const ENTRY_LEN: usize = 17;
const HEADER_LEN: usize = MAGIC.len() + 12;

type RationalVector = [[i16; 2]; 3];
type Trace = [[i16; 4]; 2];

#[derive(Debug)]
pub(super) struct PackedOperation {
    pub(super) rotation: [[i32; 3]; 3],
    pub(super) tau: RationalVector,
    pub(super) irtranslation: RationalVector,
    pub(super) traces: Vec<Trace>,
}

#[derive(Debug)]
pub(super) struct PackedSource<'a> {
    pub(super) sg: u8,
    pub(super) pir: u32,
    pub(super) label: &'a str,
    pub(super) symbol: &'a str,
    pub(super) centering: char,
    pub(super) dimension: u16,
    pub(super) irtype: u8,
    pub(super) kcount: u8,
    pub(super) rank: u8,
    pub(super) sign_width: u8,
    /// Native order; each arm holds (offset, alpha, beta, gamma).
    pub(super) affine: Vec<[RationalVector; 4]>,
    pub(super) operations: Vec<PackedOperation>,
}

struct Pool<'a> {
    offsets: &'a [[u8; 2]],
    values: &'a [u8],
}

fn take<'a, const N: usize>(tail: &mut &'a [u8], count: usize) -> Option<&'a [[u8; N]]> {
    let (head, rest) = tail.split_at_checked(count.checked_mul(N)?)?;
    *tail = rest;
    Some(head.as_chunks().0)
}

impl<'a> Pool<'a> {
    fn read(tail: &mut &'a [u8], count: usize) -> Option<Self> {
        let offsets = take::<2>(tail, count.checked_add(1)?)?;
        if offsets.first()? != &[0, 0]
            || offsets
                .windows(2)
                .any(|w| u16::from_le_bytes(w[0]) >= u16::from_le_bytes(w[1]))
        {
            return None;
        }
        let end = usize::from(u16::from_le_bytes(*offsets.last()?));
        let (values, rest) = tail.split_at_checked(end)?;
        *tail = rest;
        Some(Self { offsets, values })
    }

    fn get(&self, id: [u8; 2]) -> Option<&'a [u8]> {
        let i = usize::from(u16::from_le_bytes(id));
        let start = usize::from(u16::from_le_bytes(*self.offsets.get(i)?));
        let end = usize::from(u16::from_le_bytes(*self.offsets.get(i.checked_add(1)?)?));
        self.values.get(start..end)
    }
}

pub(super) struct Catalogue<'a> {
    entries: &'a [[u8; ENTRY_LEN]],
    strings: Pool<'a>,
    affine: Pool<'a>,
    geometry: Pool<'a>,
    traces: Pool<'a>,
    coefficients: &'a [[u8; 8]],
}

impl Catalogue<'static> {
    /// Check the embedded section bounds and sorted index. Payloads decode on demand.
    pub(super) fn embedded() -> Option<Self> {
        Self::parse(DATA)
    }
}

impl<'a> Catalogue<'a> {
    fn parse(data: &'a [u8]) -> Option<Self> {
        let (header, mut tail) = data.split_first_chunk::<HEADER_LEN>()?;
        let counts = header.strip_prefix(MAGIC)?.as_chunks::<2>().0;
        let &[records, strings, affine, geometry, traces, coefficients] = counts else {
            return None;
        };
        let [records, strings, affine, geometry, traces, coefficients] =
            [records, strings, affine, geometry, traces, coefficients]
                .map(|v| usize::from(u16::from_le_bytes(v)));
        if records != RECORD_COUNT || !(1..=256).contains(&coefficients) {
            return None;
        }
        let entries = take::<ENTRY_LEN>(&mut tail, records)?;
        if entries
            .iter()
            .map(key)
            .any(|(sg, pir)| !(1..=230).contains(&sg) || !(1..=10294).contains(&pir))
            || entries.windows(2).any(|w| key(&w[0]) >= key(&w[1]))
        {
            return None;
        }
        let catalogue = Self {
            entries,
            strings: Pool::read(&mut tail, strings)?,
            affine: Pool::read(&mut tail, affine)?,
            geometry: Pool::read(&mut tail, geometry)?,
            traces: Pool::read(&mut tail, traces)?,
            coefficients: take::<8>(&mut tail, coefficients)?,
        };
        tail.is_empty().then_some(catalogue)
    }

    pub(super) fn len(&self) -> usize {
        self.entries.len()
    }

    /// Archive index only: absence here does not report a malformed payload.
    pub(super) fn index_of(&self, sg: u8, pir: u32) -> Option<usize> {
        self.entries.binary_search_by_key(&(sg, pir), key).ok()
    }

    /// Decode one record, or return None on bad index or malformed payload.
    pub(super) fn get(&self, index: usize) -> Option<PackedSource<'a>> {
        let entry = self.entries.get(index)?;
        let (sg, pir) = key(entry);
        let (&[_, _, _, rank, sign_width, kcount, irtype], ids) = entry.split_first_chunk::<7>()?;
        let &[label_id, symbol_id, affine_id, geometry_id, traces_id] = ids.as_chunks::<2>().0
        else {
            return None;
        };
        if !(1..=3).contains(&rank) || sign_width == 0 || kcount == 0 || !(1..=3).contains(&irtype)
        {
            return None;
        }
        let label = std::str::from_utf8(self.strings.get(label_id)?).ok()?;
        let symbol = std::str::from_utf8(self.strings.get(symbol_id)?).ok()?;
        let centering = symbol.chars().next()?;
        if !matches!(centering, 'P' | 'A' | 'B' | 'C' | 'F' | 'I' | 'R') {
            return None;
        }
        let (arms, arm_tail) = self.affine.get(affine_id)?.as_chunks::<24>();
        let (geometry, geometry_tail) = self.geometry.get(geometry_id)?.as_chunks::<21>();
        let trace_ids = self.traces.get(traces_id)?;
        if !arm_tail.is_empty()
            || !geometry_tail.is_empty()
            || !(1..=24).contains(&arms.len())
            || !(1..=48).contains(&geometry.len())
            || trace_ids.len() != arms.len().checked_mul(geometry.len())?
        {
            return None;
        }
        let dimension = u16::try_from(arms.len())
            .ok()?
            .checked_mul(2 * u16::from(sign_width))?;
        let affine = arms
            .iter()
            .map(|arm| {
                let &[offset, alpha, beta, gamma] = arm.as_chunks::<6>().0 else {
                    return None;
                };
                Some([
                    vector(offset)?,
                    vector(alpha)?,
                    vector(beta)?,
                    vector(gamma)?,
                ])
            })
            .collect::<Option<Vec<_>>>()?;
        let operations = geometry
            .iter()
            .zip(trace_ids.chunks_exact(arms.len()))
            .map(|(row, ids)| {
                let (rot, translations) = row.split_first_chunk::<9>()?;
                let &[tau, irtranslation] = translations.as_chunks::<6>().0 else {
                    return None;
                };
                let &[r0, r1, r2] = rot.as_chunks::<3>().0 else {
                    return None;
                };
                let rotation = [r0, r1, r2].map(|r| r.map(|v| i32::from(signed(v))));
                let traces = ids
                    .iter()
                    .map(|&id| {
                        let &[re, im] = self.coefficients.get(usize::from(id))?.as_chunks::<4>().0
                        else {
                            return None;
                        };
                        Some([re.map(signed), im.map(signed)])
                    })
                    .collect::<Option<Vec<_>>>()?;
                Some(PackedOperation {
                    rotation,
                    tau: vector(tau)?,
                    irtranslation: vector(irtranslation)?,
                    traces,
                })
            })
            .collect::<Option<Vec<_>>>()?;
        Some(PackedSource {
            sg,
            pir,
            label,
            symbol,
            centering,
            dimension,
            irtype,
            kcount,
            rank,
            sign_width,
            affine,
            operations,
        })
    }
}

fn key(entry: &[u8; ENTRY_LEN]) -> (u8, u32) {
    (
        entry[2],
        u32::from(u16::from_le_bytes([entry[0], entry[1]])),
    )
}

fn signed(v: u8) -> i16 {
    i16::from(i8::from_le_bytes([v]))
}

fn vector([nx, dx, ny, dy, nz, dz]: [u8; 6]) -> Option<RationalVector> {
    let pairs = [[nx, dx], [ny, dy], [nz, dz]].map(|pair| pair.map(signed));
    pairs.iter().all(|pair| pair[1] > 0).then_some(pairs)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn decodes_every_record_in_archive_order() {
        let catalogue = Catalogue::embedded().unwrap();
        assert_eq!(catalogue.len(), RECORD_COUNT);
        for i in 0..catalogue.len() {
            let source = catalogue.get(i).unwrap();
            assert_eq!(catalogue.index_of(source.sg, source.pir), Some(i));
        }
        let source = catalogue.get(catalogue.index_of(1, 9).unwrap()).unwrap();
        assert_eq!(
            (source.label, source.symbol, source.centering),
            ("GP1GQ1", "P1", 'P')
        );
        assert_eq!(
            (
                source.dimension,
                source.irtype,
                source.kcount,
                source.rank,
                source.sign_width
            ),
            (2, 3, 1, 3, 1)
        );
        assert_eq!(source.affine[0][2], [[0, 1], [1, 1], [0, 1]]);
        let op = &source.operations[0];
        assert_eq!(op.rotation, [[1, 0, 0], [0, 1, 0], [0, 0, 1]]);
        assert_eq!(op.tau, [[0, 1]; 3]);
        assert_eq!(op.irtranslation, [[0, 1]; 3]);
        assert_eq!(op.traces, [[[8, 0, 0, 0], [0; 4]]]);
        assert!(catalogue.get(usize::MAX).is_none());
        assert!(catalogue.index_of(1, u32::MAX).is_none());
    }

    #[test]
    fn refuses_corrupt_layout_and_payload() {
        assert!(Catalogue::parse(&DATA[..DATA.len() - 1]).is_none());
        let mut bytes = DATA.to_vec();
        bytes.push(0);
        assert!(Catalogue::parse(&bytes).is_none());
        let strings_pool = HEADER_LEN + ENTRY_LEN * RECORD_COUNT;
        let catalogue = Catalogue::embedded().unwrap();
        // All three first records in the respective pools belong to the first PIR.
        let file_offset = |pool: &Pool<'_>| pool.values.as_ptr().addr() - DATA.as_ptr().addr();
        let mut bytes = DATA.to_vec();
        let second = HEADER_LEN + ENTRY_LEN;
        bytes[second..second + 3].copy_from_slice(&DATA[HEADER_LEN..HEADER_LEN + 3]);
        assert!(Catalogue::parse(&bytes).is_none());
        for (pos, val) in [
            (0, 0),            // magic
            (strings_pool, 1), // nonzero initial offset
        ] {
            let mut bytes = DATA.to_vec();
            bytes[pos] = val;
            assert!(Catalogue::parse(&bytes).is_none(), "byte {pos}");
        }
        for (pos, val) in [
            (HEADER_LEN + 8, 0xff),                  // bad label index
            (file_offset(&catalogue.strings), 0xff), // invalid UTF-8
            (file_offset(&catalogue.traces), 0xff),  // bad coefficient index
            (file_offset(&catalogue.affine) + 1, 0), // zero denominator
        ] {
            let mut bytes = DATA.to_vec();
            bytes[pos] = val;
            assert!(
                Catalogue::parse(&bytes).unwrap().get(0).is_none(),
                "byte {pos}"
            );
        }
    }
}
