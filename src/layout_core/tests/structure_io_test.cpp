// ctest: `rna_layout::io` (`structure_io.hpp`), the structure text readers.
// The web suite also runs them against the frozen Python results
// (`web/src/io/format_fixtures.json`); this covers each rule and each error
// message. Plain `main()` returning failures, matching `edit_test.cpp`.

#include "rna_layout/structure_io.hpp"

#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace rna_layout::io;  // NOLINT(google-build-using-namespace)

namespace {

int g_failures = 0;

void expect_true(bool condition, const char* what) {
  if (!condition) {
    std::cerr << "FAIL " << what << "\n";
    ++g_failures;
  }
}

/// The message @p call throws, or "" when it does not throw.
template <typename Call>
std::string error_of(Call&& call) {
  try {
    call();
  } catch (const std::invalid_argument& error) {
    return error.what();
  }
  return "";
}

bool mentions(const std::string& message, const char* part) {
  return message.find(part) != std::string::npos;
}

void test_pair_map_reads_every_family_and_names_bad_positions() {
  expect_true(strict_pair_map("((..))") == std::vector<int>({5, 4, -1, -1, 1, 0}), "nested pairs");
  expect_true(strict_pair_map("([)]") == std::vector<int>({2, 3, 0, 1}), "bracket families");
  expect_true(strict_pair_map("(A)a") == std::vector<int>({2, 3, 0, 1}), "letter families");
  expect_true(strict_pair_map(".,:-_~") == std::vector<int>(6, -1), "every unpaired mark");
  expect_true(mentions(error_of([] { (void)strict_pair_map("(()"); }), "'(' at position 1"),
              "an unclosed bracket is named");
  expect_true(mentions(error_of([] { (void)strict_pair_map("())"); }), "')' at position 3"),
              "an unopened bracket is named");
  expect_true(mentions(error_of([] { (void)strict_pair_map("(*)"); }), "'*' at position 2"),
              "a foreign character is named");
}

void test_pairs_become_dot_bracket() {
  expect_true(pairs_to_dot_bracket(6, {{5, 0}, {1, 4}, {1, 4}}) == "((..))",
              "either order, repeats dropped");
  expect_true(pairs_to_dot_bracket(6, {{0, 3}, {1, 4}, {2, 5}}) == "([{)]}",
              "crossing pairs take further families");
  expect_true(pairs_to_dot_bracket(4, {{0, 0}, {-1, 2}, {1, 4}}) == "....",
              "self-pairs and pairs outside the structure are left out");
  expect_true(pairs_to_dot_bracket(10, {{0, 5}, {1, 6}, {2, 7}, {3, 8}, {4, 9}}) == "([{<.)]}>.",
              "a pair crossing all four families is left out");
}

void test_text_reads_name_sequence_and_structure() {
  const StructureInput full = parse_structure_text(">demo\r\nGGGaaaTCC\n# note\n(((...)))\n");
  expect_true(full.name == "demo" && full.sequence == "GGGAAAUCC" && full.structure == "(((...)))",
              "name, sequence in upper-case RNA, structure");
  const StructureInput bare = parse_structure_text("(((...))) (-1.20)");
  expect_true(bare.name.empty() && bare.sequence.empty() && bare.structure == "(((...)))",
              "a trailing energy is dropped");
  expect_true(parse_structure_text("GGG\nAAACCC\n(((..\n.)))").structure == "(((...)))",
              "wrapped lines are joined");
  const StructureInput grouped = parse_structure_text("\xEF\xBB\xBFGGG AAA CCC\n((( ... )))");
  expect_true(grouped.sequence == "GGGAAACCC" && grouped.structure == "(((...)))",
              "a line in groups is read whole, past a byte-order mark");
  const StructureInput columns = parse_structure_text("GGGAAACCC\t(((...)))");
  expect_true(columns.sequence == "GGGAAACCC" && columns.structure == "(((...)))",
              "a sequence and its structure may share a line");
  expect_true(parse_structure_text("(((...))) ( -1.20)").structure == "(((...)))",
              "an energy in spaced brackets is dropped");
  const StructureInput duplex = parse_structure_text("GGCC&GGCC\n((((+))))");
  expect_true(duplex.structure == "(((())))" && duplex.sequence == "GGCCGGCC" &&
                  duplex.strand_ends == std::vector<int>{3},
              "a separator splits strands and is not a nucleotide");
  expect_true(parse_structure_text("GGCCGGCC\n((((+))))").strand_ends == std::vector<int>{3},
              "the sequence may leave the separators out");
  expect_true(mentions(error_of([] { (void)parse_structure_text("((((+))))+"); }),
                       "A strand separator must have nucleotides on both sides"),
              "an empty strand is rejected");
  expect_true(mentions(error_of([] { (void)parse_structure_text("GGGAAA\n(((...)))"); }),
                       "Sequence has 6 letters but the structure has 9 positions"),
              "a length mismatch is rejected");
  expect_true(mentions(error_of([] { (void)parse_structure_text("GGGAAACCC"); }),
                       "No dot-bracket structure found"),
              "text without a structure is rejected");
  expect_true(mentions(error_of([] { (void)parse_structure_text("12 34"); }),
                       "Cannot read line: \"12 34\""),
              "an unreadable line is quoted");
}

const std::string ct_text =
    "6 hairpin demo\n1 g 0 2 6 1\n2 C 1 3 5 2\n3 A 2 4 0 3\n4 t 3 5 0 4\n5 G 4 6 2 5\n6 C 5 0 1 6\n"
    "6 second\n1 A 0 2 0 1\n";
const std::string bpseq_text = "# comment\n1 G 5\n2 a 0\n3 T 0\n4 - 0\n5 C 1\nnot a row\n";

void test_tables_read() {
  const StructureInput ct = parse_ct(ct_text);
  expect_true(ct.name == "hairpin demo" && ct.sequence == "GCAUGC" && ct.structure == "((..))",
              "a connectivity table stops after its length");
  const StructureInput bpseq = parse_bpseq(bpseq_text);
  expect_true(bpseq.name.empty() && bpseq.sequence == "GAUNC" && bpseq.structure == "(...)",
              ".bpseq rows, other lines skipped");
  const StructureInput duplex = parse_ct(
      "6 duplex\n1 G 0 2 6 1\n2 G 1 3 5 2\n3 G 2 0 4 3\n4 C 0 5 3 4\n5 C 4 6 2 5\n"
      "6 C 5 0 1 6\n");
  expect_true(duplex.structure == "((()))" && duplex.strand_ends == std::vector<int>{2},
              "a strand ends where a row names no next row");
  expect_true(ct.strand_ends.empty() && bpseq.strand_ends.empty(), "one strand has no strand ends");
  expect_true(mentions(error_of([] { (void)parse_bpseq("1 G 3\n2 A 0\n3 C 0\n"); }),
                       "row 1 pairs with 3, but row 3 is unpaired"),
              "a partner named from the 5' row only is rejected");
  expect_true(mentions(error_of([] { (void)parse_bpseq("1 G 0\n2 A 0\n3 C 1\n"); }),
                       "row 3 pairs with 1, but row 1 is unpaired"),
              "a partner named from the 3' row only is rejected");
  const StructureInput fragment = parse_bpseq("11 G 13\n12 P 0\n13 C 11\n");
  expect_true(fragment.structure == "(.)" && fragment.sequence == "GNC",
              "a table numbered from elsewhere keeps its pairs, and any letter is a nucleotide");
  expect_true(parse_ct("2 x\n1 m6A 0 2 0 1\n2 G 1 0 0 2\n").sequence == "NG",
              "a nucleotide named by more than one letter is N");
  expect_true(
      mentions(error_of([] { (void)parse_bpseq("1 G 0\n1 C 0\n"); }), "Two rows are numbered 1"),
      "a number used twice is rejected");
  expect_true(mentions(error_of([] { (void)parse_bpseq("1 G 7\n2 C 0\n"); }),
                       "Row 1 pairs with 7, which the file does not hold"),
              "a partner the file lacks is rejected");
  expect_true(mentions(error_of([] { (void)parse_ct("no header"); }), "no length"),
              "a table without a length is rejected");
  expect_true(mentions(error_of([] { (void)parse_ct("5 name\n"); }), "no rows"),
              "a table without rows is rejected");
  expect_true(mentions(error_of([] { (void)parse_bpseq("# empty"); }), "no rows"),
              "an empty .bpseq is rejected");
}

void test_file_is_read_by_extension_then_by_content() {
  expect_true(parse_structure_file(ct_text, "a.CT").structure == "((..))", "extension .ct");
  expect_true(parse_structure_file(bpseq_text, "a.bpseq").structure == "(...)", "extension .bpseq");
  expect_true(parse_structure_file(ct_text, "a.txt").structure == "((..))", "a mislabeled table");
  expect_true(parse_structure_file(bpseq_text, "a.dbn").structure == "(...)",
              "a mislabeled .bpseq");
  expect_true(parse_structure_file(">x\nGGAACC\n((..))", "a.fasta").structure == "((..))", "FASTA");
  expect_true(
      mentions(error_of([] { (void)parse_structure_file("1 G 3\n2 A 0\n3 C 0\n", "a.txt"); }),
               "The pairs do not agree"),
      "a table under another ending reports what is wrong with the table");
  expect_true(mentions(error_of([] { (void)parse_structure_text(">a\n(((...)))\n>b\n((..))"); }),
                       "several records"),
              "two records are not joined into one structure");
  expect_true(mentions(error_of([] { (void)parse_structure_file("nothing here", "a.txt"); }),
                       "Cannot read line"),
              "unreadable text reports the dot-bracket error");
}

}  // namespace

int main() {
  test_pair_map_reads_every_family_and_names_bad_positions();
  test_pairs_become_dot_bracket();
  test_text_reads_name_sequence_and_structure();
  test_tables_read();
  test_file_is_read_by_extension_then_by_content();
  if (g_failures == 0) {
    std::cout << "structure_io_test: all passed\n";
  }
  return g_failures == 0 ? 0 : 1;
}
