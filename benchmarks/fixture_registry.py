"""Conformance cases shared by CLI runners and live WebAssembly reports."""
from reference import fixtures as arithmetic_fixtures
from eigen_reference import eigen_fixtures
from general_eigen_reference import general_eigen_fixtures
from vector_reference import vector_fixtures
from solve_reference import solve_fixtures
from svd_reference import svd_fixtures
from pseudoinverse_reference import pseudoinverse_fixtures
from ridge_reference import ridge_fixtures
from sparse_reference import fixtures as csr_fixtures, protocol_fixtures
from gmres_reference import fixtures as gmres_fixtures
from ilu_reference import fixtures as ilu_fixtures
from ordering_reference import fixtures as ordering_fixtures
from cholesky_reference import fixtures as cholesky_fixtures
from amd_reference import fixtures as amd_fixtures
from ic0_reference import fixtures as ic0_fixtures
from multigrid_reference import fixtures as multigrid_fixtures


def dense_fixtures():
    return (arithmetic_fixtures() + eigen_fixtures() + general_eigen_fixtures() +
            vector_fixtures() + solve_fixtures() + svd_fixtures() +
            pseudoinverse_fixtures() + ridge_fixtures())


def sparse_fixtures(*, browser=False):
    cases = (csr_fixtures() + gmres_fixtures() + ilu_fixtures() + ordering_fixtures() +
             cholesky_fixtures() + amd_fixtures() + ic0_fixtures() + multigrid_fixtures())
    # The browser calls the library directly, without the CLI's JSON serialization.
    if not browser:
        cases.extend(protocol_fixtures())
    return cases
