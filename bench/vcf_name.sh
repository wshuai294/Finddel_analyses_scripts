# Sourced by the benchmark wrappers: the name of a case's Finddel VCF under either spelling.
#   vcf_of <stem>   ->  <stem>.finddel.vcf, or <stem>.findel.vcf when only that exists (a case written before the rename),
#                       else the new name (what a writer creates). The one module that knows the old name is
#                       finddel/naming.py; it is stdlib only and is run by path, so this works for any checked-out tree.
_VCF_NAME_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
vcf_of() { python "$_VCF_NAME_DIR/../finddel/naming.py" vcf "$1"; }
