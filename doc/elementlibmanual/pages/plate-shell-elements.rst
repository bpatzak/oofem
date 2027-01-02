Plate & Shell Elements
======================


Plate & Shell Elements
----------------------

\subsubsection DKT Element  Implementation of Discrete Kirchhoff Triangle (DKT) plate
element. This element is suitable for thin plates, as the traswerse shear strain energy
is neglected. The structure should be defined in x,y plane, nodes should be numbered
anti-clockwise (positive rotation around z-axis). The element features are summarized in
:numref:`dktplatesummary`.

.. table:: DKTplate element summary
   :name: dktplatesummary
   :widths: 26 94

   +--------------------------+----------------------------------------------------------------------------------------------+
   | Keyword                  | dktplate                                                                                     |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Description              | 2D Discrete Kirchhoff Triangular plate element                                               |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Parameters               | :param:`NIP`: allows to set the number of integration points for integration of membrane     |
   |                          | terms.                                                                                       |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Unknowns                 | Three dofs (w-displacement, u and v - rotations) are required in each node.                  |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Approximation            | Quadratic approximation of rotations, cubic approximation of displacement along the edges.   |
   |                          | Note: there is no need to define interpolation for displacement on the element.              |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Integration              | Default integration of all terms using three point formula.                                  |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Features                 | Layered cross section support.                                                               |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | CS properties            | Cross section thickness is required.                                                         |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Loads                    | Body loads and surface loads are supported; a surface load (ConstantSurfaceLoad) gives three |
   |                          | components per unit area, for w, theta_x, theta_y (a force and two moments). Edge load       |
   |                          | support is beta.                                                                             |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Output                   | On output, the generalized shell strain/force momentum vectors in global coordinate system   |
   |                          | are printed, with the following meaning: :math:`s_{\varepsilon}  = \{\varepsilon_x,          |
   |                          | \varepsilon_y, \varepsilon_{xz}, \kappa_x, \kappa_y, \kappa_{xy}, \gamma_{xz},               |
   |                          | \gamma_{yz}\},\; s_{\sigma}  = \{n_x, n_y, n_{xy}, m_x, m_y, m_z, m_{xy}, q_{xz}, q_{yz}\}`  |
   |                          | where :math:`\varepsilon_x, \varepsilon_y, \varepsilon_{xy}` are membrane in plane normal    |
   |                          | deformations, :math:`\gamma_{zx}, \gamma_{xz}` are (out of plane and in plane) shear         |
   |                          | componets, :math:`\kappa_x, \kappa_y, \kappa_{xy}` are curvatures, :math:`n_x, n_y, n_{xy},  |
   |                          | q_{xz}, q_{yz}` are integral forces (normal and shear forces), and :math:`m_x, m_y, m_{xy}`  |
   |                          | are bending moments. Please note, for example, that bending moment :math:`m_x` is defined as |
   |                          | :math:`m_x=\int \sigma_x z\ dz`, so it acts along the y-axis and positive value causes       |
   |                          | tension in bottom layer.                                                                     |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Nlgeo                    | 0.                                                                                           |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Status                   | Reliable                                                                                     |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Reference                | J.L.Batoz, K.J.Bathe, L.W.Ho: A study of three-node triangular plate bending elements,       |
   |                          | IJNME, 15(12):1771-1812, 1980                                                                |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Tests/Examples           | `sm/dkt_twist01.in                                                                           |
   |                          | <https://github.com/oofem/oofem/blob/devel/tests/regression/sm/dkt_twist01.in>`_,            |
   |                          | `sm/dkt_bending01.in                                                                         |
   |                          | <https://github.com/oofem/oofem/blob/devel/tests/regression/sm/dkt_bending01.in>`_,          |
   |                          | `sm/dkt_twist02.in                                                                           |
   |                          | <https://github.com/oofem/oofem/blob/devel/tests/regression/sm/dkt_twist02.in>`_,            |
   |                          | `sm/dkt_rhombic_cantilever_4x4.in <https://github.com/oofem/oofem/blob/devel/tests/regressio |
   |                          | n/sm/dkt_rhombic_cantilever_4x4.in>`_                                                        |
   +--------------------------+----------------------------------------------------------------------------------------------+

\subsubsection QDKT Element  Implementation of Discrete Kirchhoff Theory plate quad
element (QDKT). This element is suitable for thin plates, as the traswerse shear strain
energy is neglected. The structure should be defined in x,y plane, nodes should be
numbered anti-clockwise (positive rotation around z-axis). The element features are
summarized in :numref:`qdktplatesummary`.

.. table:: QDKTplate element summary
   :name: qdktplatesummary
   :widths: 26 94

   +--------------------------+----------------------------------------------------------------------------------------------+
   | Keyword                  | qdktplate                                                                                    |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Description              | 2D Discrete Kirchhoff Quad plate element                                                     |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Parameters               | :param:`NIP`: allows to set the number of integration points for integration of membrane     |
   |                          | terms.                                                                                       |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Unknowns                 | Three dofs (w-displacement, u and v - rotations) are required in each node.                  |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Approximation            | Quadratic approximation of rotations, cubic approximation of displacement along the edges.   |
   |                          | Note: there is no need to define interpolation for displacement on the element.              |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Integration              | Default integration of all bending terms using four point formula.                           |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Features                 | Layered cross section support.                                                               |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | CS properties            | Cross section thickness is required.                                                         |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Loads                    | Body loads are supported.                                                                    |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Output                   | On output, the generalized shell strain/force momentum vectors in global coordinate system   |
   |                          | are printed, with the following meaning: :math:`s_{\varepsilon}  = \{\varepsilon_x,          |
   |                          | \varepsilon_y, \varepsilon_{xz}, \kappa_x, \kappa_y, \kappa_{xy}, \gamma_{xz},               |
   |                          | \gamma_{yz}\},\; s_{\sigma}  = \{n_x, n_y, n_{xy}, m_x, m_y, m_z, m_{xy}, q_{xz}, q_{yz}\}`  |
   |                          | where :math:`\varepsilon_x, \varepsilon_y, \varepsilon_{xy}` are membrane in plane normal    |
   |                          | deformations, :math:`\gamma_{zx}, \gamma_{xz}` are (out of plane and in plane) shear         |
   |                          | componets, :math:`\kappa_x, \kappa_y, \kappa_{xy}` are curvatures, :math:`n_x, n_y, n_{xy},  |
   |                          | q_{xz}, q_{yz}` are integral forces (normal and shear forces), and :math:`m_x, m_y, m_{xy}`  |
   |                          | are bending moments. Please note, for example, that bending moment :math:`m_x` is defined as |
   |                          | :math:`m_x=\int \sigma_x z\ dz`, so it acts along the y-axis and positive value causes       |
   |                          | tension in bottom layer.                                                                     |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Nlgeo                    | 0.                                                                                           |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Status                   | Reliable                                                                                     |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Reference                | J.L.Batoz, K.J.Bathe, L.W.Ho: A study of three-node triangular plate bending elements,       |
   |                          | IJNME, 15(12):1771-1812, 1980                                                                |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Tests/Examples           | `sm/patch_qdtk.in                                                                            |
   |                          | <https://github.com/oofem/oofem/blob/devel/tests/regression/sm/patch_qdtk.in>`_              |
   +--------------------------+----------------------------------------------------------------------------------------------+

\subsubsection CCT Element  Implementation of constant curvature triangular element for
plate analysis. Formulation based on Mindlin hypothesis. The structure should be defined
in x,y plane.  The nodes should be numbered anti-clockwise (positive rotation around
z-axis). The element features are summarized in :numref:`cctplatesummary`.

.. table:: cctplate element summary
   :name: cctplatesummary
   :widths: 26 94

   +--------------------------+----------------------------------------------------------------------------------------------+
   | Keyword                  | cctplate                                                                                     |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Description              | 2D constant curvature triangular plate element                                               |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Parameters               | :param:`NIP`: allows to set the number of integration points for integration of membrane     |
   |                          | terms.                                                                                       |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Unknowns                 | Three dofs (w-displacement, u and v - rotations) are required in each node.                  |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Approximation            | Linear approximation of rotations, quadratic approximation of displacement.                  |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Integration              | Integration of all terms using one point formula.                                            |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Features                 | Layered cross section support.                                                               |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | CS properties            | Cross section thickness is required.                                                         |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Loads                    | Body loads and surface loads are supported; a surface load gives three components per unit   |
   |                          | area, for w, theta_x, theta_y, distributed with the interpolation of the element (in which w |
   |                          | depends on the nodal rotations, so a pressure also gives nodal moments).                     |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Output                   | On output, the generalized shell strain/force momentum vectors in global coordinate system   |
   |                          | are printed, with the following meaning: :math:`s_{\varepsilon}  =\{\varepsilon_x,           |
   |                          | \varepsilon_y, \varepsilon_{xz}, \kappa_x, \kappa_y, \kappa_{xy}, \gamma_{xz},               |
   |                          | \gamma_{yz}\},\; s_{\sigma}  =\{n_x, n_y, n_{xy}, m_x, m_y, m_z, m_{xy}, q_{xz}, q_{yz}\}`   |
   |                          | where :math:`\varepsilon_x, \varepsilon_y, \varepsilon_{xy}` are membrane in plane normal    |
   |                          | deformations, :math:`\gamma_{zx}, \gamma_{xz}` are (out of plane and in plane) shear         |
   |                          | componets, :math:`\kappa_x, \kappa_y, \kappa_{xy}` are curvatures, :math:`n_x, n_y, n_{xy},  |
   |                          | q_{xz}, q_{yz}` are integral forces (normal and shear forces), and :math:`m_x, m_y, m_{xy}`  |
   |                          | are bending moments. Please note, for example, that bending moment :math:`m_x` is defined as |
   |                          | :math:`m_x=\int \sigma_x z\ dz`, so it acts along the y-axis and positive value causes       |
   |                          | tension in bottom layer.                                                                     |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Nlgeo                    | 0.                                                                                           |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Status                   | Reliable                                                                                     |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Tests/Examples           | `sm/patch_cct_02.in                                                                          |
   |                          | <https://github.com/oofem/oofem/blob/devel/tests/regression/sm/patch_cct_02.in>`_,           |
   |                          | `sm/patch200.in                                                                              |
   |                          | <https://github.com/oofem/oofem/blob/devel/tests/regression/sm/patch200.in>`_                |
   +--------------------------+----------------------------------------------------------------------------------------------+

\subsubsection CCT3D Element Implementation of constant curvature triangular element for
plate analysis. Formulation based on Mindlin hypothesis. The element could be
arbitrarily oriented in space.  The nodes should be numbered anti-clockwise (positive
rotation around element normal).  The element features are summarized in Table
:numref:`cctplate3dsummary`.

.. table:: cctplate3d element summary
   :name: cctplate3dsummary
   :widths: 26 94

   +--------------------------+----------------------------------------------------------------------------------------------+
   | Keyword                  | cctplate3d                                                                                   |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Description              | Constant curvature triangular plate element in arbitray position                             |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Parameters               | :param:`NIP`: allows to set the number of integration points for integration of membrane     |
   |                          | terms.                                                                                       |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Unknowns                 | Six dofs (u,v,w-displacements and u,v,w rotations) are in general required in each node.     |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Approximation            | Linear approximation of ratations, quadratic approximation of displacement.                  |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Integration              | Integration of all terms using one point formula.                                            |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Features                 | Layered cross section support.                                                               |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | CS properties            | Cross section thickness is required.                                                         |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Loads                    | Body loads and surface loads are supported; a surface load gives six global components per   |
   |                          | unit area (forces and moments, linear interpolation over the element).                       |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Output                   | On output, the shell force (:math:`s_f`), shell strain (:math:`s_s`), shell momentum         |
   |                          | (:math:`s_m`), and shell curvature (:math:`s_c`) tensors in global coordinate system are     |
   |                          | printed as vector form with 6 components, with the following meaning: :math:`s_f  =\{n_x,    |
   |                          | n_y, n_z, v_{yz}, v_{xz}, v_{xy}\},\; s_s  =\{\varepsilon_x, \varepsilon_y, \varepsilon_z,   |
   |                          | \gamma_{yz}, \gamma_{xz}, \gamma_{xy}\},\; s_m  =\{m_x, m_y, m_z, m_{yz}, m_{xz},            |
   |                          | m_{xy}\},\; s_c  =\{\kappa_x, \kappa_y, \kappa_z, \kappa_{yz}, \kappa_{xz}, \kappa_{xy}\}`   |
   |                          | where :math:`\varepsilon_x, \varepsilon_y, \varepsilon_z` are membrane normal deformations,  |
   |                          | :math:`\gamma_{zy}, \gamma_{zx}, \gamma_{xy}` are (out of plane and in plane) shear          |
   |                          | componets, :math:`\kappa_x, \kappa_y, \kappa_z, \kappa_{yz}, \kappa_{xz}, \kappa_{xy}` are   |
   |                          | curvatures, :math:`n_x, n_y, n_z, v_{yz}, v_{xz}, v_{xy}` are integral forces (normal and    |
   |                          | shear forces), and :math:`m_x, m_y, m_z, m_{yz}, m_{xz}, m_{xy}` are bending moments. Please |
   |                          | note, for example, that bending moment :math:`m_x` is defined as :math:`m_x=\int \sigma_x z\ |
   |                          | dz`, so it acts along the y-axis and positive value causes tension in bottom layer.          |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Nlgeo                    | 0.                                                                                           |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Status                   | Reliable                                                                                     |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Tests/Examples           | `sm/patch_cct3d.in                                                                           |
   |                          | <https://github.com/oofem/oofem/blob/devel/tests/regression/sm/patch_cct3d.in>`_             |
   +--------------------------+----------------------------------------------------------------------------------------------+

\subsubsection RerShell Element Combination of CCT plate element (Mindlin hypothesis)
with triangular plane stress element for membrane behavior. The element curvature can be
specified.  Although element requires generally six DOFs per node, no stiffness to local
rotation along z-axis (rotation around element normal) is supplied.  The element
features are summarized in :numref:`rershellsummary`.

.. table:: rershell element summary
   :name: rershellsummary
   :widths: 26 94

   +--------------------------+----------------------------------------------------------------------------------------------+
   | Keyword                  | rershell                                                                                     |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Description              | Simple shell based on combination of CCT plate element (Mindlin hypothesis) with triangular  |
   |                          | plane stress element. element can be arbitrary positioned in space.                          |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Parameters               | :param:`NIP`: allows to set the number of integration points for integration of membrane     |
   |                          | terms.                                                                                       |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Unknowns                 | Six dofs (u,v,w-displacements and u,v,w rotations) are in general required in each node.     |
   |                          | Note, that although element it requires generally six DOFs per node, no stiffness to local   |
   |                          | rotation along z-axis (rotation around element normal) is supplied.                          |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Approximation            | Linear approximation of ratations, quadratic approximation of displacement.                  |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Integration              | Integration of all terms using one point formula.                                            |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Features                 | Layered cross section support.                                                               |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | CS properties            | Cross section thickness is required.                                                         |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Loads                    | Body loads and surface loads are supported; a surface load gives six global components per   |
   |                          | unit area (forces and moments, linear interpolation over the element, as cctplate3d).        |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Output                   | On output, the shell force (:math:`s_f`), shell strain (:math:`s_s`), shell momentum         |
   |                          | (:math:`s_m`), and shell curvature (:math:`s_c`) tensors in **global coordinate system** are |
   |                          | printed as vector form with 6 components, with the following meaning: :math:`s_f  = \{n_x,   |
   |                          | n_y, n_z, v_{yz}, v_{xz}, v_{xy}\},\; s_s  = \{\varepsilon_x, \varepsilon_y, \varepsilon_z,  |
   |                          | \gamma_{yz}, \gamma_{xz}, \gamma_{xy}\},\; s_m  = \{m_x, m_y, m_z, m_{yz}, m_{xz},           |
   |                          | m_{xy}\},\; s_c  = \{\kappa_x, \kappa_y, \kappa_z, \kappa_{yz}, \kappa_{xz}, \kappa_{xy}\}`  |
   |                          | where :math:`\varepsilon_x, \varepsilon_y, \varepsilon_z` are membrane normal deformations,  |
   |                          | :math:`\gamma_{zy}, \gamma_{zx}, \gamma_{xy}` are (out of plane and in plane) shear          |
   |                          | componets, :math:`\kappa_x, \kappa_y, \kappa_z, \kappa_{yz}, \kappa_{xz}, \kappa_{xy}` are   |
   |                          | curvatures, :math:`n_x, n_y, n_z, v_{yz}, v_{xz}, v_{xy}` are integral forces (normal and    |
   |                          | shear forces), and :math:`m_x, m_y, m_z, m_{yz}, m_{xz}, m_{xy}` are bending moments. Please |
   |                          | note, for example, that bending moment :math:`m_x` is defined as :math:`m_x=\int \sigma_x z\ |
   |                          | dz`, so it acts along the y-axis and positive value causes tension in bottom layer.          |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Nlgeo                    | 0.                                                                                           |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Status                   | Reliable                                                                                     |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Tests/Examples           | `sm/patch_rershell.in                                                                        |
   |                          | <https://github.com/oofem/oofem/blob/devel/tests/regression/sm/patch_rershell.in>`_          |
   +--------------------------+----------------------------------------------------------------------------------------------+

\subsubsection tr_shell11 element Combination of CCT3D plate element (Mindlin
hypothesis) with triangular plane stress element for membrane behavior. It comes with
complete set of 6 DOFs per node.  The element features are summarized in Table
:numref:`trshell01summary`.

.. tikz:: Geometry of tr_shell11 element.

   \tikzstyle{elemnode} = [solid,draw,thin,circle,inner sep=1,fill=white]

   \begin{tikzpicture}[scale=6,>=stealth,
     x={(1cm,0cm)}, y={(0.5cm,0.5cm)}, z={(0cm,1cm)}]

    \begin{scope}
    \draw[->] (-0.05,0,0) -- (0.5,0,0) node[at end, below] {$x_g$};
    \draw[->] (0,-0.05,0) -- (0,0.5,0) node[at end, below right] {$y_g$};
    \draw[->] (0,0,-0.05) -- (0,0,0.5) node[at end, right] {$z_g$};
    \end{scope}

    \draw[very thick,-]
       (0.50, 0.10, 0.25) node[elemnode] {} node[below left] {1} -- node[midway, blue, below right] {1}
       (1.00, 0.25, 0.25) node[elemnode] {} node[right] {2}      -- node[near end, blue, above] {2}
       (0.10, 0.30, 0.50) node[elemnode] {} node[above left] {3} -- node[midway, blue, below left] {3}
       (0.50, 0.10, 0.25);

    % Shadow helps to visualize the depth
    \fill[fill=black!10]
       (0.50, 0.10, 0.) --
       (1.00, 0.25, 0.) --
       (0.10, 0.30, 0.) --
       (0.50, 0.10, 0.);

    % Draw normal (using latex arrow head, looks nicest)
    \draw[-latex] (0.5333,0.22, 0.33) -- +(0.1,-0.125,0.25) node[below right] {$\mathbf{n}$};

   \end{tikzpicture}

.. table:: tr_shell11 element summary
   :name: trshell01summary
   :widths: 26 94

   +--------------------------+----------------------------------------------------------------------------------------------+
   | Keyword                  | tr_shell11                                                                                   |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Description              | Triangular shell element combining CCT3D plate element (Mindlin hypothesis) with triangular  |
   |                          | plane stress element with rotational DOFs                                                    |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Parameters               | :param:`NIP`: allows to set the number of integration points for integration of membrane     |
   |                          | terms.                                                                                       |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Unknowns                 | Six dofs (u,v,w-displacements and u,v,w rotations) are in general required in each node.     |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Approximation            | See description of cct and trplanstrrot elements                                             |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Integration              | Four point integration, reduced integration of strain associated to normal rotation and      |
   |                          | shear terms.                                                                                 |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Features                 | Layered cross section support. Lumped mass: rho t A / 3 on the translations of each node (rho|
   |                          | the density, averaged over the layers of a layered section, t the thickness), no rotary      |
   |                          | inertia.                                                                                     |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | CS properties            | Cross section thickness is required.                                                         |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Loads                    | Body loads are supported. Boundary loads are supported (only surface loads): six global      |
   |                          | components per unit area (forces and moments), over the area in the plane of the element.    |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Output                   | On output, the shell force (:math:`s_f`), shell strain (:math:`s_s`), shell momentum         |
   |                          | (:math:`s_m`), and shell curvature (:math:`s_c`) tensors in **global coordinate system** are |
   |                          | printed as vector form with 6 components, with the following meaning: :math:`s_f  = \{n_x,   |
   |                          | n_y, n_z, v_{yz}, v_{xz}, v_{xy}\},\; s_s  = \{\varepsilon_x, \varepsilon_y, \varepsilon_z,  |
   |                          | \gamma_{yz}, \gamma_{xz}, \gamma_{xy}\},\; s_m  = \{m_x, m_y, m_z, m_{yz}, m_{xz},           |
   |                          | m_{xy}\},\; s_c  = \{\kappa_x, \kappa_y, \kappa_z, \kappa_{yz}, \kappa_{xz}, \kappa_{xy}\}`  |
   |                          | where :math:`\varepsilon_x, \varepsilon_y, \varepsilon_z` are membrane normal deformations,  |
   |                          | :math:`\gamma_{zy}, \gamma_{zx}, \gamma_{xy}` are (out of plane and in plane) shear          |
   |                          | componets, :math:`\kappa_x, \kappa_y, \kappa_z, \kappa_{yz}, \kappa_{xz}, \kappa_{xy}` are   |
   |                          | curvatures, :math:`n_x, n_y, n_z, v_{yz}, v_{xz}, v_{xy}` are integral forces (normal and    |
   |                          | shear forces), and :math:`m_x, m_y, m_z, m_{yz}, m_{xz}, m_{xy}` are bending moments. Please |
   |                          | note, for example, that bending moment :math:`m_x` is defined as :math:`m_x=\int \sigma_x z\ |
   |                          | dz`, so it acts along the y-axis and positive value causes tension in bottom layer.          |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Nlgeo                    | 0.                                                                                           |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Status                   | Reliable                                                                                     |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Tests/Examples           | `sm/trshell11_1.in                                                                           |
   |                          | <https://github.com/oofem/oofem/blob/devel/tests/regression/sm/trshell11_1.in>`_             |
   +--------------------------+----------------------------------------------------------------------------------------------+

.. _trshell01:

Tr_shell01 Element
~~~~~~~~~~~~~~~~~~

Combination of the CCT3D plate element (Mindlin hypothesis) with the triangular plane stress
element with rotational DOFs (trplanrot3d). It comes with a complete set of 6 DOFs per node. The
element features are summarized in :numref:`trshell01elemsummary`.

.. table:: tr_shell01 element summary
   :name: trshell01elemsummary
   :widths: 26 94

   +--------------------------+----------------------------------------------------------------------------------------------+
   | Keyword                  | tr_shell01                                                                                   |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Description              | Triangular shell element combining the CCT plate element with the triangular plane stress    |
   |                          | element with rotational DOFs                                                                 |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Specific parameters      | :optelemparam:`NIP{in}`                                                                      |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Parameters               | :param:`NIP`: number of integration points of both the plate and the membrane part (4 or 7,  |
   |                          | default 4; one point makes the membrane stiffness singular).                                 |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Unknowns                 | Six dofs (u,v,w-displacements and u,v,w rotations) are in general required in each node.     |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Approximation            | See description of cct and trplanrot elements                                                |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Integration              | 4 integration points by default, the same rule for the plate and the membrane part.          |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Features                 | Layered cross section support.                                                               |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | CS properties            | Cross section thickness is required.                                                         |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Loads                    | Body loads are supported. Boundary loads are supported (only surface loads): six global      |
   |                          | components per unit area (forces and moments), over the area in the plane of the element.    |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Nlgeo                    | 0.                                                                                           |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Status                   | \-                                                                                           |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Note                     | Works only with linear material models, as bending and membrane actions are uncoupled        |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Tests/Examples           | ``tests/regression/sm/trshell_defaultnip01.in``                                              |
   +--------------------------+----------------------------------------------------------------------------------------------+

\subsubsection tr_shell02 element Combination of thin-plate DKT plate element with plane
stress element (TrPlanestressRotAllman). This element comes with complete set of 6 DOFs
per node.  The element features are summarized in :numref:`trshell02summary`.

.. table:: tr_shell02 element summary
   :name: trshell02summary
   :widths: 26 94

   +--------------------------+----------------------------------------------------------------------------------------------+
   | Keyword                  | tr_shell02                                                                                   |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Description              | Triangular shell element combining DKT plate element with triangular plane stress element    |
   |                          | with rotational DOFs                                                                         |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Specific parameters      | :optelemparam:`NIP{in}`                                                                      |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Parameters               | :param:`NIP`: number of integration points of both the plate and the membrane part           |
   |                          | (default 4).                                                                                 |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Unknowns                 | Six dofs (u,v,w-displacements and u,v,w rotations) are in general required in each node.     |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Approximation            | See description of cct and trplanstrrot elements                                             |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Integration              | 4 integration points by default, the same rule for the plate and the membrane part.          |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Features                 | Layered cross section support.                                                               |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | CS properties            | Cross section thickness is required.                                                         |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Loads                    | Body loads are supported (DeadWeight: the plate part normal to the element, the membrane part|
   |                          | in its plane). Boundary loads are supported (only surface loads): six global components per  |
   |                          | unit area (forces and moments), over the area in the plane of the element.                   |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Output                   | On output, the shell force (:math:`s_f`), shell strain (:math:`s_s`), shell momentum         |
   |                          | (:math:`s_m`), and shell curvature (:math:`s_c`) tensors in **global coordinate system** are |
   |                          | printed as vector form with 6 components, with the following meaning: :math:`s_f  = \{n_x,   |
   |                          | n_y, n_z, v_{yz}, v_{xz}, v_{xy}\},\; s_s  = \{\varepsilon_x, \varepsilon_y, \varepsilon_z,  |
   |                          | \gamma_{yz}, \gamma_{xz}, \gamma_{xy}\},\; s_m  = \{m_x, m_y, m_z, m_{yz}, m_{xz},           |
   |                          | m_{xy}\},\; s_c  = \{\kappa_x, \kappa_y, \kappa_z, \kappa_{yz}, \kappa_{xz}, \kappa_{xy}\}`  |
   |                          | where :math:`\varepsilon_x, \varepsilon_y, \varepsilon_z` are membrane normal deformations,  |
   |                          | :math:`\gamma_{zy}, \gamma_{zx}, \gamma_{xy}` are (out of plane and in plane) shear          |
   |                          | componets, :math:`\kappa_x, \kappa_y, \kappa_z, \kappa_{yz}, \kappa_{xz}, \kappa_{xy}` are   |
   |                          | curvatures, :math:`n_x, n_y, n_z, v_{yz}, v_{xz}, v_{xy}` are integral forces (normal and    |
   |                          | shear forces), and :math:`m_x, m_y, m_z, m_{yz}, m_{xz}, m_{xy}` are bending moments. Please |
   |                          | note, for example, that bending moment :math:`m_x` is defined as :math:`m_x=\int \sigma_x z\ |
   |                          | dz`, so it acts along the y-axis and positive value causes tension in bottom layer.          |
   |                          | The membrane forces are the membrane stresses (averaged over the layers of a layered cross   |
   |                          | section) times the thickness.                                                                |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Nlgeo                    | 0.                                                                                           |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Status                   | \-                                                                                           |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Note                     | Works only with linear material models, as bending and membrane actions are uncoupled        |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Tests/Examples           | `sm/trshell02_test.in                                                                        |
   |                          | <https://github.com/oofem/oofem/blob/devel/tests/regression/sm/trshell02_test.in>`_,         |
   |                          | ``tests/regression/sm/trshell_defaultnip01.in``,                                             |
   |                          | ``tests/regression/sm/trshell02_forces01.in``                                                |
   +--------------------------+----------------------------------------------------------------------------------------------+

.. _quad1mindlin:

Quad1Mindlin Element
~~~~~~~~~~~~~~~~~~~~

This class implements a quadrilateral, bilinear, four-node Mindlin plate. The transverse shear
strains are the assumed strains of MITC4, so thin plates do not lock in shear; the flag
:param:`fullintegration` gives the shear of the displacements at the integration points, which
locks. Implements the lumped mass matrix. The element features are summarized in Table
:numref:`quad1mindlinsummary`.

.. table:: quad1mindlin element summary
   :name: quad1mindlinsummary
   :widths: 26 94

   +--------------------------+----------------------------------------------------------------------------------------------+
   | Keyword                  | quad1mindlin                                                                                 |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Description              | Quadrilateral, bilinear, four-node Mindlin plate                                             |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Specific parameters      | :optelemparam:`NIP{in}` :optelemparam:`fullintegration{}`                                    |
   |                          | :optelemparam:`reducedintegration{}`                                                         |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Parameters               | :param:`NIP`: allows to set the number of integration points for integration of membrane     |
   |                          | terms. :param:`fullintegration`: the transverse shear strains of the displacements at the    |
   |                          | integration points instead of the MITC4 assumed shear (the element then locks in shear for   |
   |                          | thin plates). :param:`reducedintegration`: kept for older input, it gives the MITC4 shear of |
   |                          | the default (it was the shear at the element center, which left two spurious zero energy     |
   |                          | modes per element).                                                                          |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Unknowns                 | Three dofs (w-displacement, u and v - rotation) are required in each node.                   |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Approximation            | Linear for all unknowns.                                                                     |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Integration              | Default uses 4 integration points. The transverse shear strains are the assumed strains of   |
   |                          | MITC4 [BatheDvorkin1985]_: the covariant shear strains at the midpoints of the element edges,|
   |                          | interpolated linearly across, so that the element neither locks in shear nor has spurious    |
   |                          | zero energy modes.                                                                           |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Features                 | Layered cross section support.                                                               |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | CS properties            | Cross section thickness is required.                                                         |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Loads                    | Dead weight loads, edge loads and surface loads are supported; a surface load gives three    |
   |                          | components per unit area, for w, theta_x, theta_y (a force and two moments); the acceleration|
   |                          | of DeadWeight in w is its first component (one per DOF).                                     |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Output                   | On output, the generalized shell strain/force momentum vectors in global coordinate system   |
   |                          | are printed, with the following meaning: :math:`s_{\varepsilon}  = \{\varepsilon_x,          |
   |                          | \varepsilon_y, \varepsilon_{xz}, \kappa_x, \kappa_y, \kappa_{xy}, \gamma_{xz},               |
   |                          | \gamma_{yz}\},\; s_{\sigma}  = \{n_x, n_y, n_{xy}, m_x, m_y, m_z, m_{xy}, q_{xz}, q_{yz}\}`  |
   |                          | where :math:`\varepsilon_x, \varepsilon_y, \varepsilon_{xy}` are membrane in plane normal    |
   |                          | deformations, :math:`\gamma_{zx}, \gamma_{xz}` are (out of plane and in plane) shear         |
   |                          | componets, :math:`\kappa_x, \kappa_y, \kappa_{xy}` are curvatures, :math:`n_x, n_y, n_{xy},  |
   |                          | q_{xz}, q_{yz}` are integral forces (normal and shear forces), and :math:`m_x, m_y, m_{xy}`  |
   |                          | are bending moments. Please note, for example, that bending moment :math:`m_x` is defined as |
   |                          | :math:`m_x=\int \sigma_x z\ dz`, so it acts along the y-axis and positive value causes       |
   |                          | tension in bottom layer.                                                                     |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Nlgeo                    | 0.                                                                                           |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Reference                | [RobertCook1989]_, [BatheDvorkin1985]_                                                       |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Status                   | Experimental                                                                                 |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Tests/Examples           | `sm/patch_quad1mindlin.in                                                                    |
   |                          | <https://github.com/oofem/oofem/blob/devel/tests/regression/sm/patch_quad1mindlin.in>`_      |
   |                          | `sm/quad1mindlin_mitc01.in                                                                   |
   |                          | <https://github.com/oofem/oofem/blob/devel/tests/regression/sm/quad1mindlin_mitc01.in>`_     |
   |                          | `sm/quad1mindlin_mitc02.in                                                                   |
   |                          | <https://github.com/oofem/oofem/blob/devel/tests/regression/sm/quad1mindlin_mitc02.in>`_     |
   +--------------------------+----------------------------------------------------------------------------------------------+

.. _quad1mindlinshell3d:

Quad1MindlinShell3D Element
~~~~~~~~~~~~~~~~~~~~~~~~~~~

This class implements a flat, bilinear, four-node shell element made of a Mindlin plate and a
membrane in the plane of the element. With full integration the transverse shear locks, so thin
shells come out far too stiff; the flag :param:`reducedintegration` removes the locking. The
element features are summarized in :numref:`quad1mindlinshell3dsummary`.

.. table:: quad1mindlinshell3d element summary
   :name: quad1mindlinshell3dsummary
   :widths: 26 94

   +--------------------------+----------------------------------------------------------------------------------------------+
   | Keyword                  | quad1mindlinshell3d                                                                          |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Description              | Quadrilateral, bilinear, four-node flat Mindlin shell                                        |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Specific parameters      | :optelemparam:`reducedintegration`                                                           |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Parameters               | :param:`reducedintegration`: evaluates the transverse shear strains at the element centre    |
   |                          | (selective reduced integration). Removes shear locking, but admits hourglass modes in coarse |
   |                          | meshes with few constraints.                                                                 |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Unknowns                 | Six dofs (u, v, w-displacements and u, v, w-rotations) are required in each node. The        |
   |                          | drilling rotation only gets the artificial stiffness given by the cross section              |
   |                          | (:param:`drillstiffness`).                                                                   |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Approximation            | Linear for all unknowns.                                                                     |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Integration              | 4 integration points in the element plane.                                                   |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | CS properties            | Cross section thickness is required.                                                         |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Mass matrix              | Lumped, :math:`\rho t A/4` on the translations of each node.                                 |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Loads                    | Dead weight, edge and surface loads are supported; a surface load gives six global components|
   |                          | per unit area (forces and moments), over the area in the plane of the element.               |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Nlgeo                    | 0.                                                                                           |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Reference                | [RobertCook1989]_                                                                            |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Status                   | Experimental                                                                                 |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Tests/Examples           | ``tests/regression/sm/quad1mindlinshell3d_ri01.in``,                                         |
   |                          | ``tests/regression/sm/quad1mindlinshell3d_lumpedmass01.in``                                  |
   +--------------------------+----------------------------------------------------------------------------------------------+

.. _tr2shell7:

Tr2Shell7 Element
~~~~~~~~~~~~~~~~~

This class implements a triangular, quadratic, six-node shell element. The element is a
so-called seven parameter shell with seven dofs per node -- a displacement field (3
dofs), an extensible director field (3 dofs) and a seventh dof representing inhomogenous
thickness strain. This last parameter is included in the model in order to deal with
volumetric/Poisson lock effects.

The element features are summarized in :numref:`tr2shell7summary`.

.. table:: tr2shell7 element summary
   :name: tr2shell7summary
   :widths: 26 94

   +--------------------------+----------------------------------------------------------------------------------------------+
   | Keyword                  | tr2shell7                                                                                    |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Description              | Triangular, quadratic, six-node shell with 7 dofs/node                                       |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Specific parameters      | :optelemparam:`NIP{in}`                                                                      |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Unknowns                 | Seven dofs (displacement in u, v and w-direction; change in director field in u, v and       |
   |                          | w-direction; and inhomgenous thickness stretch) are required in each node.                   |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Approximation            | Quadratic for all unknowns.                                                                  |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Integration              | Default uses 6 integration points in the midsurface plane. Number of integration points in   |
   |                          | the thickness direction is determined by the Layered cross section.                          |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Features                 | Layered cross section support.                                                               |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | CS properties            | This element must be used with a Layered cross section.                                      |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Loads                    | Edge loads, constant pressure loads and surface loads are supported. A surface load acts on  |
   |                          | the mid-surface (or the surface at its load offset) as surface 1 of a set (elementboundaries)|
   |                          | or surface 0 of the element boundaryloads. ConstantPressureLoad acts along -g1 x g2 (against |
   |                          | the normal by the node order) of the deformed surface; the external forces of                |
   |                          | StaticStructural (and NRSolver without soldepextforces) are evaluated once per step, so it   |
   |                          | follows the configuration at the start of each step. ConstantSurfaceLoad gives a traction per|
   |                          | unit initial area, its components assigned by its dofs (1, 2, 3), in the global coordinate   |
   |                          | system only (cstype 0). The XFEM variant (tr2shell7xfem) does not support surface loads.     |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Nlgeo                    | Not applicable. The implementation is for large defomrations and hence geometrical           |
   |                          | nonlinearities will always be present, regardless the value of Nlgeo.                        |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Reference                | [RagnarLarsson2011]_                                                                         |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Status                   | Experimental                                                                                 |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Tests/Examples           | `benchmark/sm/tr2shell7.in                                                                   |
   |                          | <https://github.com/oofem/oofem/blob/devel/tests/regression/benchmark/sm/tr2shell7.in>`_,    |
   |                          | `sm/staggeredsolver.in                                                                       |
   |                          | <https://github.com/oofem/oofem/blob/devel/tests/regression/sm/staggeredsolver.in>`_,        |
   |                          | ``tests/regression/sm/tr2shell7_surfaceload01.in``,                                          |
   |                          | ``tests/regression/sm/tr2shell7_pressure01.in``                                              |
   +--------------------------+----------------------------------------------------------------------------------------------+

\subsubsection MITC4Shell Element A four-node quadrilateral shell element formulated
using three-dimensional continuum mechanics theory degenerated to shell behaviour. The
element is applicable to thick and thin shells as the “mixed interpolation of tensorial
components” (MITC) approach is used to remove shear locking. The implementation is based
on the following paper: Dvorkin, E.N., Bathe, K.J.: A continuum mechanics based
four-node shell element for general non-linear analysis, Eng.Comput., Vol.1, 77-88,
1984. The strains are the covariant strains of the degenerated shell, computed from the
nodes (also out of the plane of a warped element, as in a mesh of a curved shell) and the
directors, and transformed to the local axes of the element, so that rigid motions of a
warped element are strain free.

Although element requires generally six DOFs per node, no stiffness to local rotation
along z-axis (rotation around director vector) is supplied. The element features are
summarized in :numref:`mitc4shellsummary`.

.. table:: mitc4shell element summary
   :name: mitc4shellsummary
   :widths: 26 94

   +--------------------------+----------------------------------------------------------------------------------------------+
   | Keyword                  | mitc4shell                                                                                   |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Description              | Quadrilateral, bilinear, four-node shell element using the MITC technique.                   |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Specific parameters      | :optelemparam:`NIP{in}` :optelemparam:`NIPZ{in}` :optelemparam:`directorType{in}`            |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Parameters               | :param:`NIP`: allows to set the number of integration points in local x-y plane (default 4). |
   |                          | :param:`NIPZ`: allows to set the number of integration points in local z-direction (default  |
   |                          | 2). :param:`directorType`: allows to set director vectors. Director vectors can be set as    |
   |                          | normal to the plane (:param:`directorType` = 0, default), or calculated for each node as an  |
   |                          | average of neighbouring elements of same crosssection (:param:`directorType` = 1), or can be |
   |                          | specified at crosssection (:param:`directorType` =2). :param:`NIP` is the square of the      |
   |                          | number of points along each in-plane direction (1, 4, 9, ...). With a layered cross section  |
   |                          | each layer gets max(:param:`NIPZ`, :param:`nintegrationpoints` of the cross section) points  |
   |                          | through its thickness, and each point takes the material and the density of its layer        |
   |                          | (stiffness, mass and body loads).                                                            |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Unknowns                 | Six dofs (u,v,w-displacements and u,v,w rotations) are in general required in each node. The |
   |                          | element itself gives no stiffness to the rotation around the director vector (drilling       |
   |                          | rotation); the cross section adds it with drilltype 1 (a spring of reldrillstiffness,        |
   |                          | default 0.001, times the smallest diagonal term of the elastic stiffness of the element,     |
   |                          | computed once, on the deviations of the drilling rotations from their mean over the element, |
   |                          | and 1e-3 of it on the mean) or,                                                              |
   |                          | without drilltype, with drillstiffness (k, a moment per unit area per radian, times the      |
   |                          | integral of (N - 1/4)(N - 1/4) over the element: a penalty on the drilling rotations         |
   |                          | relative to their mean over the element, as for quad1mindlinshell3d; it does not resist a    |
   |                          | rigid rotation when the directors of an element coincide, but does with directortype 1 or 2  |
   |                          | on a curved mesh, so k should be small there). Without either the drilling rotations must be |
   |                          | supported. On a curved mesh the bending of the elements needs the rotation of the shell      |
   |                          | about its normal at the nodes, so a spring on the drilling rotations themselves would        |
   |                          | stiffen the shell; the springs act mainly on their deviations from the mean.                 |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Approximation            | Linear approximation of displacements and rotations.                                         |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Integration              | Integration of all terms using Gauss integration formula in 8 points (default) or specified  |
   |                          | using :param:`NIP` and :param:`NIPZ` parameters. The transverse shear strains are the        |
   |                          | assumed strains of MITC4: the covariant shear strains at the midpoints of the element edges, |
   |                          | interpolated linearly across the element.                                                    |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Features                 | Variable cross section support.                                                              |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | CS properties            | Cross section thickness is required (measured along director vector). Director vectors       |
   |                          | components may be specified                                                                  |
   |                          | :optelemparam:`directorx{in}`:optelemparam:`directory{in}`:optelemparam:`directorz{in}` in   |
   |                          | case of :param:`directorType 2`.                                                             |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Loads                    | Body and boundary loads are supported. The components of an edge load in local coordinates   |
   |                          | (cstype 1) are in the axes of the edge: x along the edge (from its second node to its first  |
   |                          | one), y normal to the edge and to the local z (in the element plane), z = x y.               |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Output                   | On output, the shell force (:math:`s_f`), shell momentum (:math:`s_m`), shell strain         |
   |                          | (:math:`s_s`), shell curvature (:math:`s_c`), strain (:math:`\varepsilon`), and stress       |
   |                          | (:math:`\sigma`) tensors in **global coordinate system** are printed as vector form with 6   |
   |                          | components, with the following meaning: :math:`s_f  = \{n_x, n_y, n_z, v_{yz}, v_{xz},       |
   |                          | v_{xy}\},\; s_m  = \{m_x, m_y, m_z, m_{yz}, m_{xz}, m_{xy}\},\; s_s  = \{\varepsilon_x,      |
   |                          | \varepsilon_y, \varepsilon_z, \gamma_{yz}, \gamma_{xz}, \gamma_{xy}\},\; s_c  = \{\kappa_x,  |
   |                          | \kappa_y, \kappa_z, \kappa_{yz}, \kappa_{xz}, \kappa_{xy}\}\; \varepsilon = \{\varepsilon_x, |
   |                          | \varepsilon_y, \varepsilon_z, \gamma_{yz}, \gamma_{zx}, \gamma_{xy}\},\; \sigma  =           |
   |                          | \{\sigma_x, \sigma_y, \sigma_z, \sigma_{yz}, \sigma_{xz}, \sigma_{xy}\}.` where :math:`n_x,  |
   |                          | n_y, n_z, v_{yz}, v_{xz}, v_{xy}` are integral forces (normal and shear forces), and         |
   |                          | :math:`m_x, m_y, m_z, m_{yz}, m_{xz}, m_{xy}` are bending moments, :math:`\varepsilon_x,     |
   |                          | \varepsilon_y, \varepsilon_z` are membrane normal deformations, :math:`\gamma_{zy},          |
   |                          | \gamma_{zx}, \gamma_{xy}` are (out of plane and in plane) shear componets, :math:`\kappa_x,  |
   |                          | \kappa_y, \kappa_z, \kappa_{yz}, \kappa_{xz}, \kappa_{xy}` are curvatures. Please note, for  |
   |                          | example, the bending moment :math:`m_x` is defined as :math:`m_x=\int \sigma_x z\ dz`, so it |
   |                          | acts along the y-axis and a positive value causes tension on the side of positive local z    |
   |                          | (the side to which the normal of the element, given by the order of its nodes, points). The  |
   |                          | shell force (:math:`s_f`), shell momentum (:math:`s_m`), shell strain                        |
   |                          | (:math:`s_s`), and shell curvature (:math:`s_c`) tensors are evaluated at the midplane of    |
   |                          | the element (thus are constant along the thickness) while the strain (:math:`\varepsilon`),  |
   |                          | and stress (:math:`\sigma`) tensors are evaluated at each Gausspoint. The curvatures are the |
   |                          | derivatives of the in-plane strains along the local z (the strains of the top surface minus  |
   |                          | those of the bottom one, over their distance along z; :math:`\kappa_{xy}` of the engineering |
   |                          | shear strain), at the point of the mid-surface of the integration point.                     |
   |                          | The forces and moments are integrated through the thickness normal to the element (the nodal |
   |                          | thicknesses times the component of the directors along the local z, interpolated at the      |
   |                          | in-plane integration point; with tilted directors it is less than the thickness along the    |
   |                          | director), over all layers of a layered cross section. The stresses, forces and moments are  |
   |                          | those of the material statuses: the last converged state (also in the output of substeps),   |
   |                          | or the state of the mode in the export of the modes of EigenValueDynamic and                 |
   |                          | LinearStability; printing them does not evaluate the material again.                         |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Nlgeo                    | 0.                                                                                           |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Status                   | \-                                                                                           |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Tests/Examples           | `sm/scordelis_mitc4.in                                                                       |
   |                          | <https://github.com/oofem/oofem/blob/devel/tests/regression/sm/scordelis_mitc4.in>`_         |
   |                          | `sm/mitc4_curved01.in                                                                        |
   |                          | <https://github.com/oofem/oofem/blob/devel/tests/regression/sm/mitc4_curved01.in>`_          |
   |                          | `sm/mitc4_curved02.in                                                                        |
   |                          | <https://github.com/oofem/oofem/blob/devel/tests/regression/sm/mitc4_curved02.in>`_          |
   |                          | `sm/mitc4_edgeload01.in                                                                      |
   |                          | <https://github.com/oofem/oofem/blob/devel/tests/regression/sm/mitc4_edgeload01.in>`_        |
   |                          | `sm/mitc4_curvature01.in                                                                     |
   |                          | <https://github.com/oofem/oofem/blob/devel/tests/regression/sm/mitc4_curvature01.in>`_       |
   |                          | `sm/mitc4_curved03.in                                                                        |
   |                          | <https://github.com/oofem/oofem/blob/devel/tests/regression/sm/mitc4_curved03.in>`_          |
   |                          | `sm/mitc4_edgeload02.in                                                                      |
   |                          | <https://github.com/oofem/oofem/blob/devel/tests/regression/sm/mitc4_edgeload02.in>`_        |
   +--------------------------+----------------------------------------------------------------------------------------------+

Sub-soil Elements
~~~~~~~~~~~~~~~~~

.. _quad1platesubsoil:

quad1plateSubsoil Element
~~~~~~~~~~~~~~~~~~~~~~~~~

This class implements an quadrilateral, bilinear, four-node plate subsoil element.
Typically this element is combined with suitable plate element with quadrilateral
geometry to model plate element on  (elastic) subsoill foundation, but it can be used
alone. The element geometry should be define in xy plane. The element features are
summarized in :numref:`quad1platesubsoilsummary`.

.. table:: quad1platesubsoil element summary
   :name: quad1platesubsoilsummary
   :widths: 26 94

   +--------------------------+----------------------------------------------------------------------------------------------+
   | Keyword                  | quad1plateSubsoil                                                                            |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Description              | Quadrilateral, bilinear, four-node sub-soil plate element                                    |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Parameters               | :param:`NIP`: allows to set the number of integration points for integration of membrane     |
   |                          | terms.                                                                                       |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Unknowns                 | One dof (w-displacement) is required in each node.                                           |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Approximation            | Linear for transwersal displacement.                                                         |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Integration              | 4 integration points.                                                                        |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Loads                    | Surface load support.                                                                        |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Note                     | Requires material model with 2dPlateSubSoil mode support.                                    |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Reference                | [BittnarSejnoha1996]_                                                                        |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Tests/Examples           | `sm/test_wp5.in                                                                              |
   |                          | <https://github.com/oofem/oofem/blob/devel/tests/regression/sm/test_wp5.in>`_,               |
   |                          | `sm/test_wp1.in                                                                              |
   |                          | <https://github.com/oofem/oofem/blob/devel/tests/regression/sm/test_wp1.in>`_                |
   +--------------------------+----------------------------------------------------------------------------------------------+

.. _tria1platesubsoil:

Tria1PlateSubSoil Element
~~~~~~~~~~~~~~~~~~~~~~~~~

This class implements an quadrilateral, bilinear, four-node plate subsoil element.
Typically this element is combined with suitable plate element with quadrilateral
geometry to model plate element on  (elastic) subsoill foundation, but it can be used
alone. The element geometry should be define in xy plane. The element features are
summarized in :numref:`quad1platesubsoilsummary`.

.. table:: tria1platesubsoil element summary
   :name: tria1platesubsoilsummary
   :widths: 26 94

   +--------------------------+----------------------------------------------------------------------------------------------+
   | Keyword                  | tria1platesubsoil                                                                            |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Description              | Tringular, three-node sub-soil plate element with linear interpolation                       |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Unknowns                 | One dof (w-displacement) is required in each node.                                           |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Approximation            | Linear for transwersal displacement.                                                         |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Integration              | 1 integration points.                                                                        |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Loads                    | Surface load support.                                                                        |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Note                     | Requires material model with 2dPlateSubSoil mode support.                                    |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Reference                | [BittnarSejnoha1996]_                                                                        |
   +--------------------------+----------------------------------------------------------------------------------------------+
   | Tests/Examples           | `sm/test_wp5.in                                                                              |
   |                          | <https://github.com/oofem/oofem/blob/devel/tests/regression/sm/test_wp5.in>`_,               |
   |                          | `sm/test_wp2.in                                                                              |
   |                          | <https://github.com/oofem/oofem/blob/devel/tests/regression/sm/test_wp2.in>`_                |
   +--------------------------+----------------------------------------------------------------------------------------------+
