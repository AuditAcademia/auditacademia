import test from "node:test";
import assert from "node:assert/strict";
import { numbersIn, printsReported, printsValue } from "./paper-text.mjs";

const read = s => [...numbersIn(s)].map(Number).sort((a, b) => a - b);

test("Number words in a list or a range are separate numbers", () => {
  for (const [words, printed] of [
    ["three, four and five patients", [3, 4, 5]],
    ["three (6%) and five (9%) received tocilizumab, respectively", [3, 5, 6, 9]], // PMID 34922649
    ["at six and twelve months", [6, 12]],
    ["seven and eight patients, respectively", [7, 8]],
    ["between twenty and thirty percent", [20, 30]],
    ["thirty- and ninety-day mortality", [30, 90]],
    ["one hundred, two hundred and three hundred mg", [100, 200, 300]],
    ["between one hundred and two hundred thousand", [100, 200000]],
    ["five hundred, six of whom withdrew", [6, 500]],
    ["one hundred patients and six controls", [6, 100]],
    ["someone in the constructor group", []]
  ]) assert.deepEqual(read(words), printed, words);
  // The total of a list is not printed in it.
  assert.equal(printsValue("in three, four and five patients", 12), false);
  assert.equal(printsReported("in three, four and five patients", "12"), false);
  assert.equal(printsValue("in three, four and five patients", 4), true);
});

test("One number in words is read whole, however it is written", () => {
  const units = "zero one two three four five six seven eight nine ten eleven twelve thirteen fourteen fifteen sixteen seventeen eighteen nineteen".split(" ");
  const tens = "- - twenty thirty forty fifty sixty seventy eighty ninety".split(" ");
  const spell = (n, hyphen, and, comma) => n < 20 ? units[n]
    : n < 100 ? tens[Math.floor(n / 10)] + (n % 10 ? hyphen + units[n % 10] : "")
    : n < 1000 ? units[Math.floor(n / 100)] + " hundred" + (n % 100 ? and + spell(n % 100, hyphen, and, comma) : "")
    : spell(Math.floor(n / 1000), hyphen, and, comma) + " thousand" + (n % 1000 ? (n % 1000 < 100 ? and : comma) + spell(n % 1000, hyphen, and, comma) : "");
  const numbers = [...Array(1000).keys(), 1000, 1006, 1206, 12000, 21021, 104000, 250000, 300300, 999999];
  for (const hyphen of ["-", " "]) for (const and of [" and ", " "]) for (const comma of [", ", " "]) for (const n of numbers) {
    const words = spell(n, hyphen, and, comma);
    assert.deepEqual(read(words + " patients"), [n], words);
  }
  assert.deepEqual(read("Twenty-five hundred people"), [2500]);
});

test("A number does not run from one table cell into the next", () => {
  assert.deepEqual(read("Participants, No. | 281 | 151"), [151, 281]);
  assert.deepEqual(read("Deaths | forty | two"), [2, 40]);
  // Inside one cell or sentence a space can still separate thousands.
  assert.equal(printsValue("Assigned | 12 345 | 11 980", 12345), true);
});
