"""Export two measured trajectories and their paired restarts for the offline viewer."""
import json
from model import HERE, build, lengths
from study import trajectories


if __name__ == "__main__":
    build()
    out = {}
    for idx in [19,346]:
        examples = {}
        for name, n, tension, obs in trajectories(idx, dict(lengths())[idx], 4):
            if name == "start" and tension != .04:
                continue
            examples[name] = obs[:, :4].round(7).tolist()
        out[idx] = examples
    data = json.dumps(out, separators=(",", ":"))
    (HERE / "traces.js").write_text("window.twistData = " + data + ";\n")
