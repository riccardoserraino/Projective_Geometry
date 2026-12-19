# Scripts

One script per point of the homework. Each script starts with a `Settings` section. Results go to `results/<point>/<imgName>/` (clicked pairs) or `results/<point>_auto/<imgName>/` (automatic pairs). Helper functions are in [`utils/`](utils/).

---

## point1.m – vanishing line from clicked pairs
**Theory.** The segment joining two symmetric points P, P' is perpendicular to the axis, so the segments of one drawing are parallel on the ground plane and their images meet in a vanishing point v. Two drawings give v1, v2 and l'∞ = v1 × v2.

**Steps**
1. **Pairs:** clicked with `click_pairs`, saved in `data/pairs_<img>.mat` (`editPoints = 1` to drag them again).
2. **Harris refinement** (optional, `useHarris = 1`): `snap_to_harris` moves each click to the nearest strong corner.
3. **Vanishing points:** `vanishing_point`, least-squares common point of the segments (SVD on normalised points).
4. **Vanishing line:** line through v1 and v2.

## point1_auto.m – vanishing line from automatic pairs
**Steps**
1. **Search areas** (`select_roi`): one 4-corner polygon per drawing, saved in `data/roi_<img>.mat` (`redoRoi = true` to draw again).
2. **Mirrored SIFT** (`mirrored_sift_pairs`): SIFT is not invariant to reflection, so the image is matched with its mirrored copy (ratio test 0.8). Pairs shorter than `minLen` are discarded.
3. **Filter by area:** only pairs with both points inside the polygon of a drawing.
4. **RANSAC on the reflection** (`ransac_symmetry`): in the image the reflection is the harmonic homology W = I − 2·v·aᵀ/(aᵀv) (v = vanishing point, a = image of the axis), with W·p = p'. Two pairs at least `minDist` apart fix W. A pair is an inlier if its transfer error (|Wp − p'| + |Wp' − p|)/2 is below `thr`: this checks both the direction of P–P' and the position of P' along it. The best W is refitted on all its inliers.
5. **Clean-up** (`clean_pairs`): duplicates removed, `nSel` well-spread pairs passed to point 2.
6. **Vanishing points and line** from all the inliers.

## point2.m – image of the symmetry axes
**Theory.** CR(p, p'; m, v) = −1: the image m of the midpoint is the harmonic conjugate of v.

**Steps**
1. `harmonic_midpoints`: images of the midpoints.
2. `fit_line`: the axis is the line fitted to them.
3. **Check without v** (`axis_points_from_pairs`): line P_iP_j meets P'_iP'_j on the axis (same for P_iP'_j and P'_iP_j). Pairs closer than `minPairDist` are skipped (short lines have a noisy direction).

## point3.m – Euclidean rectification of the ground plane
1. **Affine step H_a:** l'∞ is sent to [0 0 1], parallelism is restored.
2. **Metric step H_m:** each segment P–P' is perpendicular to its axis; these right angles give C*∞ and H_m (Cholesky), angles are restored.
3. **H_r = H_m·H_a**, then (i) angle between the axes, (ii) coordinates of the pairs in a frame with origin at the intersection of the axes.

## point4.m – calibration matrix K
The imaged circular points h1 ± i·h2 (H = H_r⁻¹) lie on the IAC ω: h1ᵀωh2 = 0 and h1ᵀωh1 = h2ᵀωh2. Two equations per image, three unknowns for a natural camera: both images, least squares. img2 is first rotated into the pixel frame of img1.

## point5.m – position of the ground plane with respect to the camera
**Theory.** On the plane (z_w = 0) x ~ K[r1 r2 t]X = Hp·X. Hp comes from point 3 and K from point 4, so K⁻¹Hp = λ[r1 r2 t] with |r1| = |r2| = 1 (this fixes λ). Then r3 = r1 × r2 and R = [r1 r2 r3] is made exactly orthogonal with the svd. The camera centre is c_w = −Rᵀt, the plane in the camera frame is nᵀX + d = 0 with n = −R(:,3) and d = R(:,3)ᵀt, and the angle between the optical axis and the normal is γ = acos|R(3,3)|. Lengths are in rectified pixels (up to scale, different for each image); R and γ do not depend on the scale.

**Steps**
1. **Plane → image homography:** Hp = (F·H_r)⁻¹, with F = [R_f −R_f·O; 0 0 1] the frame of point 3 (origin O, x along the painting axis). K of the image is read from `results/point4(_auto)` (`useAuto`, `rotation` as in point4.m).
2. **Pose:** [r1 r2 t] = λK⁻¹Hp, sign of λ so that t_z > 0, r3 = r1 × r2, R = U·Vᵀ (svd).
3. **Plane and camera:** c_w, n, d, γ. The camera must be above the plane (d > 0), otherwise the rectified image of point 3 is mirrored (warning).
4. **Check:** the pairs of point 3 are reprojected with K[r1 r2 t] and compared with the image points (rms and max error in pixels).
5. **Figures:** `1_reprojection.png` (grid, symmetry axes and pairs of the plane drawn on the photo) and `2_camera_3d.png` (camera and plane: oblique, top and side view). Results in `results/point5(_auto)/<img>/`.

---

## utils/
| Function | What it does |
|---|---|
| `click_pairs` | Select pairs P, P' by hand |
| `snap_to_harris` | Move a click to the strongest Harris corner nearby |
| `select_roi` | 4-corner polygon around each drawing, saved to file |
| `mirrored_sift_pairs` | Candidate pairs: SIFT on the image and on its mirrored copy |
| `ransac_symmetry` | RANSAC/MSAC with the harmonic homology, refitted on the inliers |
| `clean_pairs` | Remove duplicate pairs, choose `nSel` well-spread pairs |
| `vanishing_point` | Least-squares vanishing point and residual angles |
| `harmonic_midpoints` | Images of the midpoints (harmonic conjugates of v) |
| `axis_points_from_pairs` | Axis points from intersections of symmetric lines |
| `result_path` | Folder and file of the results of each point |
| `draw_line`, `plot_pairs`, `plot_vanishing` | Figures |
| `segToLine`, `computeEuclideanAngles`, `fit_line`, `precondition`, `normalise2dpts` | Copied functions, code unchanged |
