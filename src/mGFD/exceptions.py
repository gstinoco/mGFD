"""Custom exception hierarchy for the mGFD package.

Public API
----------
mGFDError
    Base exception class for all mGFD errors.
CloudShapeError
    Raised for invalid point cloud array shapes.
InputTypeError
    Raised for unsupported field or boundary input types.
DimensionMismatchError
    Raised when array dimensions do not align with the cloud or time grid.
OperatorFormatError
    Raised for invalid differential operator coefficient vectors.
"""


class mGFDError(Exception):
    """Base exception class for all custom errors in ``mGFD``."""


class CloudShapeError(mGFDError):
    """Raised when a point cloud array does not have shape ``(m, 2)`` or ``(m, 3)``."""


class InputTypeError(mGFDError):
    """Raised when a forcing term or boundary condition has an unsupported type."""


class DimensionMismatchError(mGFDError):
    """Raised when input array dimensions do not match the cloud or time grid."""


class OperatorFormatError(mGFDError):
    """Raised when a differential operator vector has fewer than 5 coefficients."""
