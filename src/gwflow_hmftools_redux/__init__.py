"""One REDUX Task per indexed CRAM."""

from gwflow_genomics import CramSample

from .inputs import ReduxReference
from .task import redux

__all__ = ["CramSample", "ReduxReference", "redux"]
