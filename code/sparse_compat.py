"""给 scipy 的 sparse array 补 getnnz（CellTypist/scanpy 老代码仍调用它）。
必须在 import scanpy/celltypist 之前生效，故做成 sitecustomize 风格的小模块，
在脚本顶部显式 import。"""
import scipy.sparse as sp

for cls in (sp.csr_array, sp.csc_array, sp.coo_array):
    if not hasattr(cls, "getnnz"):
        cls.getnnz = lambda self, axis=None: self._getnnz(axis)  # noqa: SLF001
