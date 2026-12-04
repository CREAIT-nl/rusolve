//! The model as the local search sees it: a plain copy of what the solver holds, so the
//! detection and the search run (and are tested) without a `HighsMipSolver`.

use crate::lp_data::hconst::HighsVarType;
use crate::mip::HighsMipSolver;

/// Row-wise matrix, row bounds, column costs and bounds, global-domain bounds, integrality,
/// the incumbent and the root LP solution. `inc` and `lp` are empty when there is none.
pub(crate) struct ModelView {
    pub n: usize,
    pub m: usize,
    pub ars: Vec<usize>,
    pub ari: Vec<usize>,
    pub arv: Vec<f64>,
    pub rlo: Vec<f64>,
    pub rup: Vec<f64>,
    pub cost: Vec<f64>,
    pub col_lower: Vec<f64>,
    pub col_upper: Vec<f64>,
    pub dom_lower: Vec<f64>,
    pub dom_upper: Vec<f64>,
    pub integer: Vec<bool>,
    pub inc: Vec<f64>,
    pub lp: Vec<f64>,
    pub feastol: f64,
}

impl ModelView {
    /// Reads exactly what the search read from the solver before the view existed.
    pub(crate) fn from_solver(ms: &HighsMipSolver) -> ModelView {
        let model = mip_model!(ms);
        let n = model.num_col_ as usize;
        let m = model.num_row_ as usize;
        let gd = ms.mipdata_.workers[0].get_global_domain();
        let dom = &ms.mipdata_.domains[gd];
        let ars = &ms.mipdata_.a_rstart_;
        let nnz = if m == 0 { 0 } else { ars[m] as usize };
        ModelView {
            n,
            m,
            ars: ars.iter().take(m + 1).map(|&s| s as usize).collect(),
            ari: ms.mipdata_.a_rindex_[..nnz]
                .iter()
                .map(|&c| c as usize)
                .collect(),
            arv: ms.mipdata_.a_rvalue_[..nnz].to_vec(),
            rlo: (0..m).map(|i| ms.row_lower_2(i as _)).collect(),
            rup: (0..m).map(|i| ms.row_upper_2(i as _)).collect(),
            cost: (0..n).map(|j| ms.col_cost_2(j as _)).collect(),
            col_lower: model.col_lower_[..n].to_vec(),
            col_upper: model.col_upper_[..n].to_vec(),
            dom_lower: dom.col_lower_[..n].to_vec(),
            dom_upper: dom.col_upper_[..n].to_vec(),
            integer: (0..n)
                .map(|j| model.integrality_[j] != HighsVarType::kContinuous)
                .collect(),
            inc: ms.mipdata_.incumbent.clone(),
            lp: if ms.mipdata_.rootlpsol.len() == n {
                ms.mipdata_.rootlpsol.clone()
            } else {
                Vec::new()
            },
            feastol: ms.mipdata_.feastol,
        }
    }
}
