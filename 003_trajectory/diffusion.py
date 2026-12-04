from pathlib import Path

import palantir
import pandas as pd

out = Path(__file__).resolve().parent
pca = pd.read_csv(out / "pca.csv", index_col=0)
# 使用官方默认扩散参数，输出多尺度空间供定根和 Palantir 使用。
dm = palantir.utils.run_diffusion_maps(pca)
ms = palantir.utils.determine_multiscale_space(dm)
ms.to_csv(out / "diffusion_space.csv")
print(f"Palantir {palantir.__version__}: {ms.shape}", flush=True)
