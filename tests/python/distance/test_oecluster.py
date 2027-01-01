"""Template-aligned tests for the vallis.chem.distance bindings."""


class TestPackageImports:
    """Test that core package symbols import correctly."""

    def test_core_symbols(self):
        """Verify core classes and functions are available."""
        from vallis.chem import distance
        for name in ("pdist", "cdist", "load", "DenseStorage", "Matrix",
                     "CrossMatrix", "FingerprintComparison", "ROCSComparison"):
            assert hasattr(distance, name), name
        # The protein comparison is vallis-bio's, and the abstract base is gone.
        assert not hasattr(distance, "SuperposeComparison")
        assert not hasattr(distance, "DistanceMatrix")


class TestNativeMoleculePassing:
    """Verify cross-SWIG-runtime typemaps work for molecule arguments."""

    def test_fingerprint_comparison_accepts_oemolbase(self, aspirin_mol, ethanol_mol):
        """Verify FingerprintComparison accepts OEGraphMol from openeye.oechem.

        This test confirms the cross-SWIG-runtime typemap works: molecules
        created by openeye.oechem are accepted by this module without
        needing SMILES serialization.
        """
        from vallis.chem import distance
        dist = distance.pdist([aspirin_mol, ethanol_mol], "fingerprint")
        assert dist.num_samples == 2
        assert dist.num_pairs == 1
