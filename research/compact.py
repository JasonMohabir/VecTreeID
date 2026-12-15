import json
import pickle
from pathlib import Path as P

tax = {
    k: [tuple(x) for x in v] for k, v in json.loads(P("tax.json").read_text()).items()
}
P("tax.pkl").write_bytes(pickle.dumps(tax))
