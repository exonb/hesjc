//! Tables <-> records: the table layer and the cell formats of the family live in `he_rec`; re-exported here for hesjc and
//! hesjc_anno. A row type is a `#[derive(he_rec::Rec)]` struct (the column names are its field names, or `#[rec("name")]`).
pub use he_rec::table::*;
pub use he_rec::{Col, Cols, Fix, FromRec, Ints, List, Na, Num, Nums, PyBool, Rec, Row, Sci, B01};
