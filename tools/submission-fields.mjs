// Common source and evidence rules for standalone questions and AI Peer View findings.
export const validText = (s, min, max) => typeof s === "string" && s.trim().length >= min &&
  s.length <= max && !/^(?:<.*>|tbd|todo|unknown|none|n\/a|\.+)$/i.test(s.trim());

export const publicUrl = x => {
  try {
    const u = new URL(x);
    return typeof x === "string" && ["https:", "http:"].includes(u.protocol) && !u.username && !u.password;
  } catch { return false; }
};

export function checkConcernFields(d, at = "concern") {
  if (!["paper", "review"].includes(d.about)) throw Error(`${at}.about must be paper or review.`);
  if (!publicUrl(d.source_url)) throw Error(`${at}.source_url must link to a public source supporting the concern.`);
  for (const [field, min, max] of [["locator", 4, 350], ["concern", 20, 600], ["evidence", 10, 1500],
    ["why_it_matters", 10, 800], ["how_to_check", 10, 1000]]) {
    if (!validText(d[field], min, max)) throw Error(`Explain ${at}.${field} in ${min} to ${max} characters.`);
  }
}
