# Certified OPE-ratio bounds in a mixed three-dimensional O(2) bootstrap system

Replay companion, version 1.0.0. Manuscript author: Will Strinz.

## Verify

Use Python 3.10 or later with assertions enabled. From the archive root:

    python -m pip install -r helium_review/requirements.txt
    python -B verify.py

The wrapper checks the 15 pinned files, copies only those files to an empty
temporary directory, runs both checkers, and compares the two fresh JSON
receipts with the references. It leaves the extracted archive unchanged.
Alternatively, run both stages manually from the archive root:

    python -B helium_review/replay_shuttle.py
    python -B interval_audit/certify_ratio_extension.py --output extension.json

Neither script needs an optimizer. The first verifies identity and
nonisolated-spectrum positivity over the full dimension box, as well as the
original finite ratio strips. Its identity and spectrum bounds are independent
of the isolated OPE coefficients. The second checks the matching model and
witness digests and verifies isolated-action positivity over the enlarged
ratio domains, including the unbounded right ray. It does not run or verify
completion of the first stage. The published theorem needs both stages.

The first stage writes helium_review/shuttle-proof.json; compare it with
helium_review/evidence/shuttle-proof.json. The second stage's reference is
interval_audit/ratio-extension-results.json. Both receipts are evidence, not
inputs to either checker. The model file has historical current/stress
inputs and a twist-floor field; these are not used in the live spectrum test.

## Provenance and scope

AI assistance contributed to the witness search, proof, implementation,
and manuscript. The supplementary ratio extension and its checker came
from a separate AI review of the finite-strip result. The subsequent AI
review examined the radial measure and the composition of the two checkers.
These reviews are not journal peer review.

The result is conditional on the paper's dimension, OPE and spectral
hypotheses; it does not exclude the experimental helium exponent. Python,
python-flint/Arb, and the analytic reduction in the paper are part of the
verification basis.

