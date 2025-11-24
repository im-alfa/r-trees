use crate::geo::DegreesFeet;
use glam::DVec3;
use rstar::{Envelope, RTree, RTreeObject, SelectionFunction, AABB};
use std::f64;

mod geo;

const NM_TO_FEET: f32 = 6076.12;
const NM_TO_M: f32 = 1852.0;

#[derive(Debug, Clone)]
struct ViewBox {
    top_left: DVec3,
    bottom_right: DVec3,
}

impl ViewBox {
    /// Creates a new ViewBox from a position and a view range.
    /// The cube wraps a virtual sphere around the position.
    fn new(position: DegreesFeet, view_range: f32) -> Self {
        let distance_meters = view_range * NM_TO_M;
        let distance_feet = view_range * NM_TO_FEET;

        let hypotenuse = distance_meters.hypot(distance_meters);

        let mut top_left = position.displace(45.0, hypotenuse as f64);
        top_left.altitude += distance_feet / 2f32;

        let mut bottom_right = position.displace(225.0, hypotenuse as f64);
        bottom_right.altitude -= distance_feet / 2f32;
        bottom_right.altitude = f32::max(0.0, bottom_right.altitude);

        ViewBox {
            top_left: top_left.radians().to_3d_ecef(),
            bottom_right: bottom_right.radians().to_3d_ecef(),
        }
    }

    fn get_rectangle(&self) -> AABB<[f64; 3]> {
        AABB::from_corners(self.top_left.to_array(), self.bottom_right.to_array())
    }
}

#[derive(Debug, Clone)]
struct TransceiverLeaf {
    id: usize,
    position: DVec3,
    view_box: ViewBox,
}

impl TransceiverLeaf {
    fn new(position: DegreesFeet, view_range: f32) -> Self {
        TransceiverLeaf {
            id: 0,
            position: position.radians().to_3d_ecef(),
            view_box: ViewBox::new(position, view_range),
        }
    }
}

impl RTreeObject for TransceiverLeaf {
    type Envelope = AABB<[f64; 3]>;

    fn envelope(&self) -> Self::Envelope {
        self.view_box.get_rectangle()
    }
}

impl SelectionFunction<TransceiverLeaf> for TransceiverLeaf {
    fn should_unpack_parent(&self, envelope: &AABB<[f64; 3]>) -> bool {
        envelope.intersects(&self.view_box.get_rectangle())
    }

    fn should_unpack_leaf(&self, leaf: &TransceiverLeaf) -> bool {
        self.view_box
            .get_rectangle()
            .contains_point(&leaf.position.to_array())
    }
}

impl SelectionFunction<TransceiverLeaf> for ViewBox {
    fn should_unpack_parent(&self, envelope: &AABB<[f64; 3]>) -> bool {
        envelope.intersects(&self.get_rectangle())
    }

    fn should_unpack_leaf(&self, leaf: &TransceiverLeaf) -> bool {
        self.get_rectangle()
            .contains_point(&leaf.position.to_array())
    }
}

fn main() {
    let clients = vec![
        TransceiverLeaf::new(DegreesFeet::new(40.613436, -4.504839, 5000f32), 17f32),
        TransceiverLeaf::new(DegreesFeet::new(40.364863, -4.465014, 5000f32), 50f32),
        TransceiverLeaf::new(DegreesFeet::new(40.511063, -4.873568, 5000f32), 50f32),
    ];

    let tree = RTree::bulk_load(clients.clone());

    tree.iter().for_each(|point| {
        dbg!("{:?}", point);
    });

    let found = tree.locate_with_selection_function(clients[0].clone());

    found.for_each(|point| {
        dbg!("{:?}", point);
    });
}
