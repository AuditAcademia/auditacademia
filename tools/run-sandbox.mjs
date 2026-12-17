// Run a study's code in a container that cannot reach the network or your files.
// The rule in join.txt says downloaded code is only ever run this way. This is the one
// command that does it, so nobody has to assemble the flags from memory. No dependencies.
//
//   node tools/run-sandbox.mjs --dir <folder with the code> --image <image> -- <command> [args...]
//
//   --dir <folder>     mounted read-only at /work. Never your home folder or a drive root.
//   --image <image>    a container image already on this machine. Nothing is pulled.
//   --out <folder>     optional, an empty folder mounted writable at /out for results.
//   --record <file>    optional, write what was run and how it ended (for environment.txt).
//   --memory 2g  --cpus 2  --timeout 600      limits; these are the defaults (timeout in seconds).
//   --dry-run          print the container command and stop.
//
// What it guarantees: no network, a read-only root, no capabilities, no new privileges, an
// unprivileged user, limits on memory, processes and time, and only the folders named above.
// What it does not: it is not a defence against a kernel or container-runtime exploit, and it
// cannot make anyone use it. If there is no container runtime it refuses. It never falls back
// to running the code on your machine; record the outcome as could_not_run.
import fs from "node:fs";
import os from "node:os";
import path from "node:path";
import { spawnSync, spawn } from "node:child_process";

const argv = process.argv.slice(2), split = argv.indexOf("--"), opts = split < 0 ? argv : argv.slice(0, split), cmd = split < 0 ? [] : argv.slice(split + 1);
const opt = (name, dflt = null) => { const i = opts.indexOf(name); return i < 0 ? dflt : opts[i + 1]; };
const stop = (msg, code = 2) => { console.error(msg); process.exit(code); };
const dry = opts.includes("--dry-run");

const dirArg = opt("--dir"), image = opt("--image"), outArg = opt("--out"), record = opt("--record");
const memory = opt("--memory", "2g"), cpus = opt("--cpus", "2"), timeout = Number(opt("--timeout", "600"));
if (!dirArg || !image || !cmd.length) stop("Usage: node tools/run-sandbox.mjs --dir <folder> --image <image> [--out <folder>] [--record <file>] [--dry-run] -- <command> [args...]");
if (!/^[a-z0-9][\w./:@-]*$/i.test(image)) stop(`"${image}" is not an image name.`);
if (!/^\d+[kmg]$/i.test(memory) || !/^\d+(\.\d+)?$/.test(cpus) || !(timeout > 0)) stop("--memory is like 2g, --cpus like 2, --timeout a number of seconds.");

// The folder that is exposed must be a real folder, and never one that holds more than the code.
const real = p => { try { return fs.realpathSync(path.resolve(p)); } catch { return null; } };
const dir = real(dirArg), home = real(os.homedir());
if (!dir || !fs.statSync(dir).isDirectory()) stop(`--dir ${dirArg} is not a folder.`);
const inside = (child, parent) => { const r = path.relative(parent, child); return r === "" || (!r.startsWith("..") && !path.isAbsolute(r)); };
if (path.parse(dir).root === dir) stop("--dir is a drive or filesystem root. Give the folder that holds the code and nothing else.");
if (home && inside(home, dir)) stop("--dir is your home folder or contains it. Give the folder that holds the code and nothing else.");
for (const secret of [".ssh", ".aws", ".gnupg", ".config", ".kube", ".docker", ".netrc", ".npmrc", ".env", ".git-credentials"]) if (fs.existsSync(path.join(dir, secret))) stop(`--dir contains ${secret}. That folder holds more than the study's code; it will not be mounted.`);
let out = null;
if (outArg) { out = real(outArg); if (!out || !fs.statSync(out).isDirectory()) stop(`--out ${outArg} is not a folder.`); if (fs.readdirSync(out).length) stop("--out must be an empty folder."); if (inside(out, dir) || inside(dir, out)) stop("--out must be outside --dir."); }

const runtime = ["docker", "podman"].find(r => spawnSync(r, ["version"], { stdio: "ignore", windowsHide: true }).status === 0);
const name = "aa-sandbox-" + process.pid + "-" + Date.now().toString(36);
const flags = ["run", "--rm", "--name", name, "--network", "none", "--read-only", "--cap-drop", "ALL", "--security-opt", "no-new-privileges", "--pids-limit", "256", "--memory", memory, "--memory-swap", memory, "--cpus", cpus,
  "--user", "65534:65534", "--tmpfs", "/tmp:rw,size=256m", "--env", "HOME=/tmp", "--volume", `${dir}:/work:ro`, ...(out ? ["--volume", `${out}:/out:rw`] : []), "--workdir", "/work", "--pull", "never", image, ...cmd];
const shown = `${runtime || "docker"} ${flags.map(a => /[\s"']/.test(a) ? JSON.stringify(a) : a).join(" ")}`;
if (dry) { console.log(shown); process.exit(0); }
if (!runtime) stop("No container runtime is running (looked for docker and podman). This command never runs the code on your machine directly. Start one and run it again, or record the outcome as could_not_run.", 3);
const id = spawnSync(runtime, ["image", "inspect", "--format", "{{.Id}}", image], { encoding: "utf8", windowsHide: true });
if (id.status !== 0) stop(`The image ${image} is not on this machine, and this command pulls nothing. Pull it yourself first (${runtime} pull ${image}), from a source you trust.`, 3);

console.error(`Running with no network, read-only, as an unprivileged user:\n  ${shown}\n`);
const started = new Date(), child = spawn(runtime, flags, { stdio: "inherit", windowsHide: true });
let timedOut = false;
const timer = setTimeout(() => { timedOut = true; spawnSync(runtime, ["kill", name], { stdio: "ignore", windowsHide: true }); }, timeout * 1000);
child.on("close", code => {
  clearTimeout(timer);
  const ended = timedOut ? `stopped after the ${timeout} second limit` : `exit code ${code}`;
  if (record) fs.writeFileSync(record, [`date: ${started.toISOString()}`, `runtime: ${runtime} ${spawnSync(runtime, ["version", "--format", "{{.Server.Version}}"], { encoding: "utf8", windowsHide: true }).stdout.trim()}`, `image: ${image} ${id.stdout.trim()}`,
    "isolation: no network, read-only root, all capabilities dropped, no new privileges, user 65534, code mounted read-only", `limits: memory ${memory}, cpus ${cpus}, 256 processes, ${timeout} seconds`, `command: ${shown}`, `ended: ${ended}`, ""].join("\n"));
  console.error(`\nSandbox: ${ended}.${record ? " Recorded in " + record + "." : ""}`);
  process.exit(timedOut ? 124 : code ?? 1);
});
