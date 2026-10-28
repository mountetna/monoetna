import React, {
  useCallback,
  useContext,
  useState,
  useEffect,
  useMemo
} from 'react';
import 'regenerator-runtime/runtime';

import ImageList from '@material-ui/core/ImageList';
import ImageListItem from '@material-ui/core/ImageListItem';
import TextField from '@material-ui/core/TextField';
import {makeStyles} from '@material-ui/core/styles';
import InputAdornment from '@material-ui/core/InputAdornment';
import SearchIcon from '@material-ui/icons/Search';
import Autocomplete from '@material-ui/lab/Autocomplete';

import {VulcanContext} from '../../contexts/vulcan_context';
import {Workflow, WorkspaceMinimal} from '../../api_types';
import WorkspaceCard from './workspace_card';
import Grid from '@material-ui/core/Grid';
import { workflowByIdFromWorkflows } from '../../selectors/workflow_selectors';
import { updateWorkflowsWorkspaces } from '../../actions/vulcan_actions';
import {showErrors, getWorkspaces, updateWorkspace, deleteWorkspace} from '../../contexts/api';

const useStyles = makeStyles((theme) => ({
  workspaces: {
    boxShadow: '0 0 15px 0px #f5f5f5 inset'
  }
}));

export default function WorkspacesGrid({
  project_name,
  workflowId,
  tags,
  searchString,
  allWorkflows,
  accessibleWorkspaces
}: {
  project_name: string;
  workflowId?: number | null;
  tags?: string[];
  searchString?: string;
  allWorkflows: Workflow[];
  accessibleWorkspaces: WorkspaceMinimal[];
}) {
  const {
    loadWorkspaces,
    showError
  } = useContext(VulcanContext);

  if (!accessibleWorkspaces) return null;
  const [filteredWorkspaces, setFilteredWorkspaces] = useState<WorkspaceMinimal[]>(accessibleWorkspaces);

  const classes = useStyles();

  const handleOnRename = useCallback(
    async (workspace: WorkspaceMinimal) => {
      if (!workspace.workspace_id) return;
      const newTitle = prompt(
        'Please enter a new workspace title',
        workspace.name || ''
      );

      if (!newTitle) return;

      try {
        const update = await updateWorkspace(project_name, workspace.workspace_id, newTitle, undefined);

        await loadWorkspaces();
      } catch (e) {
        showError(e);
      }
    },
    [ project_name ]
  );

  const handleOnRemove = useCallback(
    async (workspace: WorkspaceMinimal) => {
      if (!workspace.workspace_id) return;
      const doDelete = confirm(
        'This action will permanently delete this workspace and all of its files, a non-reversible action.'
      );
      if (!doDelete) return;

      try {
        await deleteWorkspace(project_name, workspace.workspace_id)

        await loadWorkspaces();
      } catch (e) {
        showError(e)
      }
    },
    [ showErrors, deleteWorkspace, project_name, accessibleWorkspaces]
  );

  const hasTag = (workspace: WorkspaceMinimal, tags) => {
    if (!tags || 0 === tags.length) return true;
    if (!workspace.tags || 0 === workspace.tags.length) return false;

    return (workspace.tags?.filter((t) => tags.includes(t)) || []).length > 0;
  }

  const matchesSearch = useCallback(
    (workspace: WorkspaceMinimal) => {
      if (!searchString || '' === searchString) return true;

      const regex = new RegExp(searchString, 'i');
      return (
        workspace.name?.match(regex) ||
        workspace.user_email?.match(regex) ||
        workflowByIdFromWorkflows(workspace.workflow_id, allWorkflows)?.name.match(regex)
      );
    },
    [searchString]
  );

  useEffect(() => {
    let results = accessibleWorkspaces
      .filter((workspace) => matchesSearch(workspace) && hasTag(workspace, tags))
      .sort((a, b) => {
        if (null == a.workspace_id) return -1;
        if (null == b.workspace_id) return 1;
        return a.workspace_id - b.workspace_id;
      });

    if (workflowId) {
      setFilteredWorkspaces(
        results.filter((workspace) => workspace.workflow_id === workflowId)
      );
    } else {
      setFilteredWorkspaces([...results]);
    }
  }, [accessibleWorkspaces, matchesSearch, tags, workflowId]);

  return (
    <Grid className={classes.workspaces} container direction='row'>
      {filteredWorkspaces.map(
        (workspace: WorkspaceMinimal, index: number) => {
          return (
            <WorkspaceCard
              key={index}
              workspace={workspace}
              // onCopy={() => handleOnCopy(workspace)}
              onRemove={() => handleOnRemove(workspace)}
              onRename={() => handleOnRename(workspace)}
            />
          );
        }
      )}
    </Grid>
  );
}
