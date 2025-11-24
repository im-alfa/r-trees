use glam::{DVec3, Vec3Swizzles};
use std::f64::consts::PI;
use std::ops::{Deref, DerefMut};

use rstar::Point;

// Most of these functions are inspired by those on
// http://www.movable-type.co.uk/scripts/latlong.html

pub const FT_TO_M: f32 = 0.3048;
pub const NM_TO_M: f64 = 1852.;
pub const KNOTS_TO_MS: f64 = NM_TO_M / 3600.;
pub const EARTH_RADIUS: f64 = 6371e3;
pub const EARTH_RADIUS_MAX: f64 = 6378137.;
const EARTH_FLATTENING: f64 = 1. / 298.257223563;
const E2: f64 = EARTH_FLATTENING * (2. - EARTH_FLATTENING);

#[inline]
fn normalise_angle_f64(v: f64, range: f64) -> f64 {
    v - (v / range).floor() * range
}

#[inline]
fn normalise_angle_central_f64(v: f64, range: f64) -> f64 {
    normalise_angle_f64(v + range * 0.5, range) - range * 0.5
}

#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Degrees {
    pub latitude: f64,
    pub longitude: f64,
}

impl Degrees {
    pub fn new(latitude: f64, longitude: f64) -> Degrees {
        Degrees {
            latitude,
            longitude,
        }
    }

    pub fn radians(self) -> Radians {
        Radians {
            latitude: self.latitude.to_radians(),
            longitude: self.longitude.to_radians(),
        }
    }

    pub fn with_altitude(self, altitude: f32) -> DegreesFeet {
        DegreesFeet {
            surface: self,
            altitude,
        }
    }

    pub fn normalised(self) -> Degrees {
        Degrees {
            latitude: normalise_angle_central_f64(self.latitude, 180.),
            longitude: normalise_angle_central_f64(self.longitude, 360.),
        }
    }

    pub fn haversine_bearing_and_distance(self, other: Degrees) -> (f64, f64) {
        let (bearing, distance) = self
            .radians()
            .haversine_bearing_and_distance(other.radians());
        (bearing.to_degrees(), distance)
    }

    pub fn mid_point(self, other: Degrees) -> Degrees {
        self.radians().mid_point(other.radians()).degrees()
    }

    pub fn lerp(self, other: Degrees, t: f64) -> Degrees {
        self.radians().lerp(other.radians(), t).degrees()
    }

    pub fn displace(self, bearing: f64, distance: f64) -> Degrees {
        self.radians()
            .displace(bearing.to_radians(), distance)
            .degrees()
    }

    pub fn intersection(self, bearing: f64, other: Degrees, other_bearing: f64) -> Degrees {
        self.radians()
            .intersection(
                bearing.to_radians(),
                other.radians(),
                other_bearing.to_radians(),
            )
            .degrees()
    }
}

impl Point for Degrees {
    type Scalar = f64;
    const DIMENSIONS: usize = 2;

    fn generate(mut generator: impl FnMut(usize) -> Self::Scalar) -> Self {
        Degrees::new(generator(1), generator(0))
    }

    fn nth(&self, index: usize) -> Self::Scalar {
        match index {
            0 => self.longitude,
            1 => self.latitude,
            _ => unreachable!(),
        }
    }

    fn nth_mut(&mut self, index: usize) -> &mut Self::Scalar {
        match index {
            0 => &mut self.longitude,
            1 => &mut self.latitude,
            _ => unreachable!(),
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct DegreesFeet {
    pub surface: Degrees,
    pub altitude: f32,
}

impl Deref for DegreesFeet {
    type Target = Degrees;

    fn deref(&self) -> &Self::Target {
        &self.surface
    }
}

impl DerefMut for DegreesFeet {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.surface
    }
}

impl DegreesFeet {
    pub fn new(latitude: f64, longitude: f64, altitude: f32) -> DegreesFeet {
        DegreesFeet {
            surface: Degrees {
                latitude,
                longitude,
            },
            altitude,
        }
    }

    pub fn radians(self) -> RadiansMetres {
        RadiansMetres {
            surface: self.surface.radians(),
            altitude: self.altitude * FT_TO_M,
        }
    }

    pub fn normalised(self) -> DegreesFeet {
        DegreesFeet {
            surface: self.surface.normalised(),
            altitude: self.altitude,
        }
    }

    pub fn displace(self, bearing: f64, distance: f64) -> DegreesFeet {
        DegreesFeet {
            surface: self.surface.displace(bearing, distance),
            altitude: self.altitude,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Radians {
    pub latitude: f64,
    pub longitude: f64,
}

impl Radians {
    pub fn new(latitude: f64, longitude: f64) -> Radians {
        Radians {
            latitude,
            longitude,
        }
    }

    pub fn degrees(self) -> Degrees {
        Degrees {
            latitude: self.latitude.to_degrees(),
            longitude: self.longitude.to_degrees(),
        }
    }

    pub fn with_altitude(self, altitude: f32) -> RadiansMetres {
        RadiansMetres {
            surface: self,
            altitude,
        }
    }

    pub fn normalised(self) -> Radians {
        Radians {
            latitude: normalise_angle_central_f64(self.latitude, PI),
            longitude: normalise_angle_central_f64(self.longitude, PI * 2.),
        }
    }

    pub fn normal_spherical(self) -> DVec3 {
        let (sa, ca) = self.latitude.sin_cos();
        let (so, co) = self.longitude.sin_cos();
        let x = so * ca;
        let y = co * ca;
        let z = sa;
        DVec3::new(x, y, z)
    }

    pub fn to_3d_spherical(self) -> DVec3 {
        self.normal_spherical() * EARTH_RADIUS
    }

    pub fn haversine_bearing_and_distance(self, other: Radians) -> (f64, f64) {
        let a0 = self.latitude;
        let a1 = other.latitude;
        let delta_lat = other.latitude - self.latitude;
        let delta_lon = other.longitude - self.longitude;

        let sda = (delta_lat / 2.).sin();
        let sdo = (delta_lon / 2.).sin();
        let ca1 = a1.cos();

        let a = sda * sda + a0.cos() * a1.cos() * sdo * sdo;
        let c = 2. * a.sqrt().atan2((1. - a).sqrt());
        let distance = EARTH_RADIUS * c;

        let y = delta_lon.sin() * ca1;
        let x = a0.cos() * a1.sin() - a0.sin() * ca1 * delta_lon.cos();
        let o = y.atan2(x);
        let o = if o < 0. { o + 2. * PI } else { o };
        (o, distance)
    }

    /// Cheaper distance estimation than haversine - accurate up to a couple of metres.
    pub fn spherical_distance(self, other: Radians) -> f64 {
        let delta_o = other.longitude - self.longitude;
        let (sa0, ca0) = self.latitude.sin_cos();
        let (sa1, ca1) = other.latitude.sin_cos();
        (sa0 * sa1 + ca0 * ca1 * delta_o.cos()).acos() * EARTH_RADIUS
    }

    /// Very approximate distance. Suitable for small distances or estimations.
    pub fn equirectangular_distance(self, other: Radians) -> f64 {
        let x = (other.longitude - self.longitude) * ((self.latitude + other.latitude) / 2.).cos();
        let y = other.latitude - self.latitude;
        (x * x + y * y).sqrt() * EARTH_RADIUS
    }

    pub fn mid_point(self, other: Radians) -> Radians {
        let delta_longitude = other.longitude - self.longitude;

        let (a_s, a_c) = self.latitude.sin_cos();
        let (b_s, b_c) = other.latitude.sin_cos();
        let (d_s, d_c) = delta_longitude.sin_cos();

        let ax = a_c;
        let ay = 0.;
        let az = a_s;
        let bx = b_c * d_c;
        let by = b_c * d_s;
        let bz = b_s.sin();
        let cx = ax + bx;
        let cy = ay + by;
        let cz = az + bz;

        Radians {
            latitude: cz.atan2((cx * cx + cy * cy).sqrt()),
            longitude: self.longitude + cy.atan2(cx),
        }
    }

    pub fn lerp(self, other: Radians, t: f64) -> Radians {
        let d_latitude = other.latitude - self.latitude;
        let d_longitude = other.longitude - self.longitude;

        let o = (d_latitude / 2.).sin();
        let p = (d_longitude / 2.).sin();

        let (aas, aac) = self.latitude.sin_cos();
        let (bas, bac) = other.latitude.sin_cos();

        let q = o * o + aac * bac * p * p;
        let r = 2. * q.sqrt().atan2((1. - q).sqrt());

        let d = 1. / r.sin();
        if !d.is_finite() {
            return self;
        }

        let (aos, aoc) = self.longitude.sin_cos();
        let (bos, boc) = other.longitude.sin_cos();

        let s = ((1. - t) * r).sin() * d;
        let t = (t * r).sin() * d;

        let x = s * aac * aoc + t * bac * boc;
        let y = s * aac * aos + t * bac * bos;
        let z = s * aas + t * bas;

        Radians {
            latitude: z.atan2((x * x + y * y).sqrt()),
            longitude: y.atan2(x),
        }
    }

    pub fn displace(self, bearing: f64, distance: f64) -> Radians {
        let d_angle = distance / EARTH_RADIUS;

        let (sa0, ca0) = self.latitude.sin_cos();
        let (s_angle, c_angle) = d_angle.sin_cos();
        let (s_bearing, c_bearing) = bearing.sin_cos();

        let sa1 = sa0 * c_angle + ca0 * s_angle * c_bearing;
        let y = s_bearing * s_angle * ca0;
        let x = c_angle - sa0 * sa1;
        let latitude = sa1.asin();
        let longitude = self.longitude + y.atan2(x);
        let longitude = normalise_angle_central_f64(longitude, PI * 2.);

        Radians {
            latitude,
            longitude,
        }
    }

    pub fn intersection(self, bearing: f64, other: Radians, other_bearing: f64) -> Radians {
        let a = self;
        let b = other;
        let ba = bearing;
        let bb = other_bearing;

        let (saa, caa) = self.latitude.sin_cos();
        let (sba, cba) = other.latitude.sin_cos();

        let d_latitude = b.latitude - self.latitude;
        let d_longitude = b.longitude - self.longitude;
        let shda = (d_latitude / 2.).sin();
        let shdo = (d_longitude / 2.).sin();
        let d_angle = 2. * ((shda * shda + caa * cba * shdo * shdo).sqrt()).asin();
        if d_angle.abs() < 1e-8 {
            return self;
        }

        let (sda, cda) = d_angle.sin_cos();
        let cq = (sba - saa * cda) / (sda * caa);
        let cr = (saa - sba * cda) / (sda * cba);
        let q = cq.clamp(-1., 1.).acos(); // protect against rounding errors
        let r = cr.clamp(-1., 1.).acos(); // protect against rounding errors

        let (s, t) = if (b.longitude - a.latitude).sin() > 0. {
            (q, 2. * PI - r)
        } else {
            (2. * PI - q, r)
        };

        let a1 = ba - s;
        let a2 = t - bb;
        let (sa1, ca1) = a1.sin_cos();
        let (sa2, ca2) = a2.sin_cos();
        if (sa1 == 0. && sa2 == 0.) || (sa1 * sa2) < 0. {
            return self;
        }

        let ca3 = -ca1 * ca2 + sa1 * sa2 * cda;
        let dam = (sda * sa1 * sa2).atan2(ca2 + ca1 * ca3);
        let (sdam, cdam) = dam.sin_cos();
        let latitude = (saa * cdam + caa * sdam * ba.cos()).clamp(-1., 1.).asin();
        let longitude = a.longitude + (ba.sin() * sdam * caa).atan2(cdam - saa * latitude.sin());

        Radians {
            latitude,
            longitude,
        }
    }

    pub fn cross_dot(self, bearing: f64, other: Radians) -> (f64, f64) {
        let (d_bearing, distance) = self.haversine_bearing_and_distance(other);
        let d_fraction = distance / EARTH_RADIUS;
        let d_angle = d_bearing - bearing;
        let (sdf, cdf) = d_fraction.sin_cos();
        let sda = d_angle.sin();

        let angle = (sdf * sda).asin();
        let dot = (cdf / angle.cos().abs()).acos() * ((-d_angle).cos()).signum();

        (angle * EARTH_RADIUS, dot * EARTH_RADIUS)
    }
}

impl Point for Radians {
    type Scalar = f64;
    const DIMENSIONS: usize = 2;

    fn generate(mut generator: impl FnMut(usize) -> Self::Scalar) -> Self {
        Radians::new(generator(1), generator(0))
    }

    fn nth(&self, index: usize) -> Self::Scalar {
        match index {
            0 => self.longitude,
            1 => self.latitude,
            _ => unreachable!(),
        }
    }

    fn nth_mut(&mut self, index: usize) -> &mut Self::Scalar {
        match index {
            0 => &mut self.longitude,
            1 => &mut self.latitude,
            _ => unreachable!(),
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct RadiansMetres {
    pub surface: Radians,
    pub altitude: f32,
}

impl Deref for RadiansMetres {
    type Target = Radians;

    fn deref(&self) -> &Self::Target {
        &self.surface
    }
}

impl DerefMut for RadiansMetres {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.surface
    }
}

impl RadiansMetres {
    pub fn new(latitude: f64, longitude: f64, altitude: f32) -> RadiansMetres {
        RadiansMetres {
            surface: Radians {
                latitude,
                longitude,
            },
            altitude,
        }
    }

    pub fn degrees(self) -> DegreesFeet {
        DegreesFeet {
            surface: self.surface.degrees(),
            altitude: self.altitude / FT_TO_M,
        }
    }

    pub fn normalised(self) -> RadiansMetres {
        RadiansMetres {
            surface: self.surface.normalised(),
            altitude: self.altitude,
        }
    }

    pub fn mid_point(self, other: RadiansMetres) -> RadiansMetres {
        RadiansMetres {
            surface: self.surface.mid_point(other.surface),
            altitude: (self.altitude + other.altitude) * 0.5,
        }
    }

    pub fn displace(self, bearing: f64, distance: f64) -> RadiansMetres {
        RadiansMetres {
            surface: self.surface.displace(bearing, distance),
            altitude: self.altitude,
        }
    }

    pub fn to_spherical(self) -> (f64, f64, f64) {
        let (sphi, cphi) = self.latitude.sin_cos();
        let rc = EARTH_RADIUS_MAX / (1. - E2 * sphi * sphi).sqrt();
        let p = (rc + self.altitude as f64) * cphi;
        let z = (rc * (1. - E2) + self.altitude as f64) * sphi;
        let r = (p * p + z * z).sqrt();
        ((z / r).asin(), self.longitude, r)
    }

    pub fn to_3d_ecef(self) -> DVec3 {
        let (sa, ca) = self.latitude.sin_cos();
        let (so, co) = self.longitude.sin_cos();
        let alt = self.altitude as f64;

        let ff = (1. - EARTH_FLATTENING) * (1. - EARTH_FLATTENING);
        let c = 1. / (ca * ca + ff * sa * sa).sqrt();
        let s = c * ff;

        let x = (EARTH_RADIUS_MAX * c + alt) * ca * co;
        let y = (EARTH_RADIUS_MAX * c + alt) * ca * so;
        let z = (EARTH_RADIUS_MAX * s + alt) * sa;
        DVec3::new(x, y, z)
    }

    pub fn from_3d_ecef(ecef: DVec3) -> RadiansMetres {
        let ff = (1. - EARTH_FLATTENING) * (1. - EARTH_FLATTENING);

        let asq = EARTH_RADIUS_MAX * EARTH_RADIUS_MAX;
        let b = (asq * (1. - ff)).sqrt();
        let bsq = b * b;
        let ep = ((asq - bsq) / bsq).sqrt();
        let p = ecef.xy().length_squared();
        let th = (EARTH_RADIUS_MAX * ecef.z).atan2(b * p);
        let (sin_th, cos_th) = th.sin_cos();
        let longitude = ecef.y.atan2(ecef.x);
        let latitude = (ecef.z + ep * ep * b * sin_th * sin_th * sin_th)
            .atan2(p - ff * EARTH_RADIUS_MAX * cos_th * cos_th * cos_th);
        let (sin_lat, cos_lat) = latitude.sin_cos();
        let n = EARTH_RADIUS_MAX / (1. - ff * sin_lat * sin_lat).sqrt();
        let altitude = p / cos_lat - n;
        RadiansMetres {
            surface: Radians {
                latitude,
                longitude,
            },
            altitude: altitude as f32,
        }
    }

    pub fn to_3d_spherical(self) -> DVec3 {
        self.surface.normal_spherical() * (EARTH_RADIUS + self.altitude as f64)
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Metres(pub DVec3);

impl Point for Metres {
    type Scalar = f64;
    const DIMENSIONS: usize = 3;

    fn generate(mut generator: impl FnMut(usize) -> Self::Scalar) -> Self {
        Metres(DVec3::new(generator(0), generator(1), generator(2)))
    }

    fn nth(&self, index: usize) -> Self::Scalar {
        match index {
            0 => self.0.x,
            1 => self.0.y,
            2 => self.0.z,
            _ => unreachable!(),
        }
    }

    fn nth_mut(&mut self, index: usize) -> &mut Self::Scalar {
        match index {
            0 => &mut self.0.x,
            1 => &mut self.0.y,
            2 => &mut self.0.z,
            _ => unreachable!(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_point() {
        let d = Degrees {
            latitude: 51.88695465,
            longitude: 0.250549017,
        };
        assert_eq!(
            Radians {
                latitude: 0.905598197475482,
                longitude: 0.004372905284285245,
            },
            d.radians()
        );
        assert_eq!(d, d.radians().degrees());
    }

    #[test]
    fn test_mid_point() {
        let a = Degrees {
            latitude: 0.,
            longitude: -90.0,
        };
        let b = Degrees {
            latitude: 0.,
            longitude: 90.,
        };
        let c = Degrees {
            latitude: 0.,
            longitude: 0.,
        };
        assert_eq!(c, a.mid_point(b));
        assert_eq!(c, a.lerp(b, 0.5));

        let (heading, distance) = a.haversine_bearing_and_distance(c);
        let d = a.displace(heading, distance);
        assert!(d.latitude.abs() < 1e-8);
        assert!(d.longitude.abs() < 1e-8);
    }

    #[test]
    fn test_intersection() {
        let a = Degrees {
            latitude: -45.,
            longitude: 0.,
        };
        let b = Degrees {
            latitude: 0.,
            longitude: -90.0,
        };
        let c = Degrees {
            latitude: 0.,
            longitude: 0.,
        };
        let d = a.intersection(0., b, 90.);
        assert_eq!(c, d);
    }
}
