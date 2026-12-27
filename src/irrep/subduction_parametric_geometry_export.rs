//! Headerless TSV for offline geometry review (run ignored with --nocapture).
//! E: parent SG, child SG, zero-based ordinal, row-major T^T (nine entries).
//! C: child SG, signed effective k (three entries, one row per component).
//! E_ERR / C_ERR: same key fields, then the error instead of coordinates.

use super::{SubgroupEmbedding, child_components, query};
use crate::irrep::generated_data::ISOTROPY_SUBGROUPS;
use crate::irrep::isotropy::IsotropySubgroup;

#[test]
#[ignore = "exports the full ordinary geometry census to stdout"]
fn export_ordinary_parametric_geometry() {
    let mut ordinals = Vec::with_capacity(ISOTROPY_SUBGROUPS.len());
    for sg in 1..=230 {
        let parent_symbol = query::sg_info(sg).map_or("?", |info| info.0);
        for record in query::irreps_of(sg) {
            let Some(single) = record.as_single_valued() else {
                continue;
            };
            match child_components(record) {
                Ok(components) => {
                    for component in components {
                        let k = component.effective_k;
                        println!("C\t{sg}\t{}\t{}\t{}", k.get(0), k.get(1), k.get(2));
                    }
                }
                Err(error) => println!("C_ERR\t{sg}\t{}: {error:?}", record.ml),
            }

            for (local, &subgroup_record) in single.subgroups().iter().enumerate() {
                let ordinal = usize::from(record._iso_start) + local;
                ordinals.push(ordinal);
                let subgroup = IsotropySubgroup {
                    parent_sg: sg,
                    parent_symbol,
                    k: record.k_vector(),
                    irrep_ml: record.ml,
                    irrep_bc: record.bc,
                    irrep_dim: record.dim,
                    ordinal,
                    record: subgroup_record,
                };
                let child = subgroup_record.sg;
                match SubgroupEmbedding::from_isotropy_subgroup(&subgroup) {
                    Ok(embedding) => {
                        // The affine origin and child shift do not enter k_H = T^T k_G.
                        let transpose = embedding.transform().matrix().transpose();
                        let [[a, b, c], [d, e, f], [g, h, i]] = *transpose.rows();
                        println!(
                            "E\t{sg}\t{child}\t{ordinal}\t{a}\t{b}\t{c}\t{d}\t{e}\t{f}\t{g}\t{h}\t{i}"
                        );
                    }
                    Err(error) => println!("E_ERR\t{sg}\t{child}\t{ordinal}\t{error:?}"),
                }
            }
        }
    }
    ordinals.sort_unstable();
    assert!(ordinals.into_iter().eq(0..ISOTROPY_SUBGROUPS.len()));
}
