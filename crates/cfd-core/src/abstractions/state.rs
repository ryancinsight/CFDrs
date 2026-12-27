//! Simulation state representations.

use eunomia::{FloatElement, RealField};
use indexmap::IndexMap;
use leto::{Array1, geometry::Vector3};
use serde::{Deserialize, Serialize};

use crate::time::{self, Instant, StepSize};

/// Trait for simulation states
pub trait SimulationState: Send + Sync {
    /// Scalar type
    type Scalar: RealField + FloatElement;

    /// Current simulation time point.
    fn time(&self) -> Instant<Self::Scalar>;

    /// Set the current simulation time point.
    fn set_time(&mut self, time: Instant<Self::Scalar>);

    /// Strictly positive time step.
    fn time_step(&self) -> StepSize<Self::Scalar>;

    /// Set the strictly positive time step.
    fn set_time_step(&mut self, dt: StepSize<Self::Scalar>);

    /// Get the iteration count
    fn iteration(&self) -> usize;

    /// Increment the iteration count
    fn increment_iteration(&mut self);

    /// Reset the state
    fn reset(&mut self);
}

/// Field variable types
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum FieldVariable {
    /// Pressure
    Pressure,
    /// Velocity (vector)
    Velocity,
    /// Temperature
    Temperature,
    /// Density
    Density,
    /// Custom field
    Custom(u32),
}

/// Generic field data
#[derive(Debug, Clone, Serialize, Deserialize)]
pub enum FieldData<T: RealField + Copy> {
    /// Scalar field
    Scalar(Array1<T>),
    /// Vector field
    Vector(Vec<Vector3<T>>),
}

impl<T: RealField + Copy> FieldData<T> {
    /// Create a scalar field with given size
    #[must_use]
    pub fn scalar(size: usize) -> Self {
        Self::Scalar(Array1::from_elem([size], T::ZERO))
    }

    /// Create a vector field with given size
    #[must_use]
    pub fn vector(size: usize) -> Self {
        Self::Vector(vec![Vector3::zeros(); size])
    }

    /// Get the size of the field
    #[must_use]
    pub fn len(&self) -> usize {
        match self {
            Self::Scalar(v) => v.size(),
            Self::Vector(v) => v.len(),
        }
    }

    /// Check if the field is empty
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }
}

/// Simulation state implementation for field variables and time integration
#[derive(Debug, Clone)]
pub struct FieldState<T: RealField + FloatElement + Copy> {
    /// Current simulation time point.
    pub time: Instant<T>,
    /// Strictly positive time step.
    pub time_step: StepSize<T>,
    /// Iteration count
    pub iteration: usize,
    /// Field variables
    pub fields: IndexMap<FieldVariable, FieldData<T>>,
}

impl<T: RealField + FloatElement + Copy> FieldState<T> {
    /// Create a new field state at the epoch with a 1 ms step.
    #[must_use]
    pub fn new() -> Self {
        Self {
            time: time::epoch(),
            time_step: time::step_from_seconds(<T as FloatElement>::from_f64(1e-3))
                .unwrap_or_else(|_| unreachable!("1e-3 s is a finite positive step")),
            iteration: 0,
            fields: IndexMap::new(),
        }
    }
}

impl<T: RealField + FloatElement + Copy> FieldState<T> {
    /// Add a scalar field
    pub fn add_scalar_field(&mut self, var: FieldVariable, size: usize) {
        self.fields.insert(var, FieldData::scalar(size));
    }

    /// Add a vector field
    pub fn add_vector_field(&mut self, var: FieldVariable, size: usize) {
        self.fields.insert(var, FieldData::vector(size));
    }

    /// Get a scalar field
    pub fn scalar_field(&self, var: FieldVariable) -> Option<&Array1<T>> {
        match self.fields.get(&var) {
            Some(FieldData::Scalar(v)) => Some(v),
            _ => None,
        }
    }

    /// Get a mutable scalar field
    pub fn scalar_field_mut(&mut self, var: FieldVariable) -> Option<&mut Array1<T>> {
        match self.fields.get_mut(&var) {
            Some(FieldData::Scalar(v)) => Some(v),
            _ => None,
        }
    }

    /// Get a vector field
    pub fn vector_field(&self, var: FieldVariable) -> Option<&[Vector3<T>]> {
        match self.fields.get(&var) {
            Some(FieldData::Vector(v)) => Some(v),
            _ => None,
        }
    }

    /// Get a mutable vector field
    pub fn vector_field_mut(&mut self, var: FieldVariable) -> Option<&mut Vec<Vector3<T>>> {
        match self.fields.get_mut(&var) {
            Some(FieldData::Vector(v)) => Some(v),
            _ => None,
        }
    }
}

impl<T: RealField + FloatElement + Copy> Default for FieldState<T> {
    fn default() -> Self {
        Self::new()
    }
}

impl<T: RealField + FloatElement + Copy> SimulationState for FieldState<T> {
    type Scalar = T;

    fn time(&self) -> Instant<Self::Scalar> {
        self.time
    }

    fn set_time(&mut self, time: Instant<Self::Scalar>) {
        self.time = time;
    }

    fn time_step(&self) -> StepSize<Self::Scalar> {
        self.time_step
    }

    fn set_time_step(&mut self, dt: StepSize<Self::Scalar>) {
        self.time_step = dt;
    }

    fn iteration(&self) -> usize {
        self.iteration
    }

    fn increment_iteration(&mut self) {
        self.iteration += 1;
    }

    fn reset(&mut self) {
        self.time = time::epoch();
        self.iteration = 0;
        // Reset field data to zeros
        for field in self.fields.values_mut() {
            match field {
                FieldData::Scalar(v) => v.fill(T::ZERO),
                FieldData::Vector(v) => v.iter_mut().for_each(|x| *x = Vector3::zeros()),
            }
        }
    }
}

/// State snapshot for checkpointing
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(bound(
    serialize = "T: serde::Serialize + FloatElement",
    deserialize = "T: serde::Deserialize<'de> + FloatElement"
))]
pub struct StateSnapshot<T: RealField + FloatElement + Copy> {
    /// Simulation time point, stored as SI seconds.
    #[serde(serialize_with = "time::serialize_instant")]
    #[serde(deserialize_with = "time::deserialize_instant")]
    pub time: Instant<T>,
    /// Iteration number
    pub iteration: usize,
    /// Serialized state data
    pub data: Vec<u8>,
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::time;
    use leto::Storage;

    #[test]
    fn test_core_state() {
        let mut state = FieldState::<f64>::new();
        state.add_scalar_field(FieldVariable::Pressure, 10);
        state.add_vector_field(FieldVariable::Velocity, 10);

        assert_eq!(state.fields.len(), 2);
        assert!(state.scalar_field(FieldVariable::Pressure).is_some());
        assert!(state.vector_field(FieldVariable::Velocity).is_some());

        state.set_time(time::instant_from_seconds(1.0).expect("finite test time"));
        state.increment_iteration();
        assert_eq!(time::instant_seconds(state.time()), 1.0);
        assert_eq!(state.iteration(), 1);
    }

    #[test]
    fn field_state_reset_clears_leto_fields() {
        let mut state = FieldState::<f64>::new();
        state.add_scalar_field(FieldVariable::Pressure, 3);
        state.add_vector_field(FieldVariable::Velocity, 2);

        state
            .scalar_field_mut(FieldVariable::Pressure)
            .expect("pressure field registered")[1] = 5.0;
        state
            .vector_field_mut(FieldVariable::Velocity)
            .expect("velocity field registered")[0] = Vector3::new(1.0, 2.0, 3.0);
        state.set_time(time::instant_from_seconds(2.0).expect("finite test time"));
        state.increment_iteration();

        state.reset();

        assert_eq!(state.time(), time::epoch());
        assert_eq!(state.iteration(), 0);
        assert_eq!(
            state
                .scalar_field(FieldVariable::Pressure)
                .expect("pressure field registered")
                .storage()
                .as_slice(),
            &[0.0, 0.0, 0.0]
        );
        assert_eq!(
            state
                .vector_field(FieldVariable::Velocity)
                .expect("velocity field registered"),
            &[Vector3::zeros(), Vector3::zeros()]
        );
    }

    #[test]
    fn field_data_scalar_round_trips_as_leto_array() {
        let mut state = FieldState::<f64>::new();
        state.add_scalar_field(FieldVariable::Pressure, 2);
        state
            .scalar_field_mut(FieldVariable::Pressure)
            .expect("pressure field registered")[0] = 4.0;

        let encoded = serde_json::to_string(&state.fields[&FieldVariable::Pressure])
            .expect("serde_json serialization");
        let decoded: FieldData<f64> =
            serde_json::from_str(&encoded).expect("serde_json deserialization");

        match decoded {
            FieldData::Scalar(values) => {
                assert_eq!(values.shape(), [2]);
                assert_eq!(values.storage().as_slice(), &[4.0, 0.0]);
            }
            FieldData::Vector(_) => panic!("expected scalar field data"),
        }
    }
}
