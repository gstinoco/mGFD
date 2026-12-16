"""
mGFD.exceptions - Custom Exception Hierarchy

Overview:
    Defines domain-specific exception classes raised by mGFD for invalid point cloud shapes,
    unsupported field or boundary inputs, array dimension mismatches, and malformed operators.

Public API:
    mGFDError                   Base exception class for all mGFD errors.
    CloudShapeError             Raised for invalid point cloud array shapes.
    InputTypeError              Raised for unsupported field or boundary input types.
    DimensionMismatchError      Raised when array dimensions do not align with the cloud or time.
    OperatorFormatError         Raised for invalid differential operator coefficient vectors.

Credits:
    All the codes presented below were developed by:
        Dr. Gerardo Tinoco-Guerrero
        Dr. Francisco Javier Domínguez-Mota
        Dr. José Alberto Guzmán-Torres
        Universidad Michoacana de San Nicolás de Hidalgo
        gerardo.tinoco@umich.mx

    With the funding of:
        Secretary of Science, Humanities, Technology and Innovation, SECIHTI. México.
        Coordination of Scientific Research, CIC-UMSNH. México.
        Aula CIMNE-Morelia. México.
        SIIIA MATH: Soluciones de Ingeniería. México.

    Based on the theoretical concepts presented in:
        "mGFD: A meshless generalized finite difference method",
        Gerardo Tinoco-Guerrero, Francisco Javier Domínguez-Mota, José Alberto Guzmán-Torres,
        Gabriela Pedraza-Jiménez, José Gerardo Tinoco-Ruiz,
        Computers & Mathematics with Applications, Volume 195 (2025) 396-418.
        https://doi.org/10.1016/j.camwa.2025.07.034

Date:
    August, 2026.
Last Modification:
    December, 2026.
"""


class mGFDError(Exception):
    """
    Base exception class for all custom errors in ``mGFD``.
    """


class CloudShapeError(mGFDError):
    """
    Raised when a point cloud array does not have shape ``(m, 2)`` or ``(m, 3)``.
    """


class InputTypeError(mGFDError):
    """
    Raised when a forcing term or boundary condition has an unsupported type.
    """


class DimensionMismatchError(mGFDError):
    """
    Raised when input array dimensions do not match the cloud or time grid.
    """


class OperatorFormatError(mGFDError):
    """
    Raised when a differential operator vector has fewer than 5 coefficients.
    """
